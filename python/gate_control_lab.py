#!/usr/bin/env python3
"""
GATE Control Lab  -  Nyquist, Bode & Stability trainer
=======================================================
An interactive desktop app for GATE (EE / EC / IN) aspirants studying
frequency-response stability:

  1. Nyquist & Stability  - full Nyquist contour (incl. infinite arcs from
                            jw-axis poles), step-by-step P, N, Z = P + N
                            solution, crossings, GM / PM, linked Bode cursor
  2. Bode & Margins       - exact + asymptotic magnitude, phase, corner
                            frequencies, gain / phase margin markers
  3. Stability vs K       - range of K for stability, the "-1/K" trick
  4. Principle of Argument- map any contour through F(s), watch N = Z - P
  5. GATE Practice        - endless auto-generated PYQ-style questions with
                            worked solutions and scoring
  6. Notes & Roadmap      - formula sheet + study plan for your resources

Run      :  python gate_control_lab.py
Needs    :  Python 3.8+, numpy, matplotlib   (Tkinter ships with Python)
            pip install numpy matplotlib
Self-test:  python gate_control_lab.py --selftest <output_folder>
"""
from __future__ import annotations

import ast
import math
import random
import re
import sys
from dataclasses import dataclass, field
from types import SimpleNamespace

import numpy as np

# ======================================================================
# 1. Small helpers
# ======================================================================


def fmt(x, sig=4):
    """Readable number: 4 significant digits, no '-0', unicode infinity."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not np.isfinite(x):
        return "∞" if x > 0 else "−∞"
    if abs(x) < 1e-12:
        x = 0.0
    s = f"{x:.{sig}g}"
    if "e" in s:
        mant, ex = s.split("e")
        s = f"{mant}×10^{int(ex)}"
    return s.replace("-", "−")


def wrap180(a):
    """Wrap an angle in degrees to [-180, 180)."""
    return (a + 180.0) % 360.0 - 180.0


def ang_str(a):
    """Angle in (-360, 0] with the axis it lies along, e.g. '−90° (−ve imaginary axis)'."""
    a = -((-a) % 360.0)
    if abs(a) < 1e-9:
        a = 0.0
    names = {0: "+ve real axis", -90: "−ve imaginary axis",
             -180: "−ve real axis", -270: "+ve imaginary axis"}
    r = int(round(a))
    txt = f"{fmt(a)}°"
    if abs(a - r) < 1e-6 and r in names:
        txt += f" ({names[r]})"
    return txt


def roots_str(r):
    """List roots, grouping complex-conjugate pairs as a ± jb."""
    out = []
    for z in sorted(np.atleast_1d(r), key=lambda v: (v.real, v.imag)):
        z = complex(z)
        if abs(z.imag) <= 1e-9 * max(1.0, abs(z)):
            out.append(fmt(z.real))
        elif z.imag > 0:
            out.append(f"{fmt(z.real)} ± j{fmt(z.imag)}")
    return ", ".join(out) if out else "none"


def _trim(c):
    c = np.atleast_1d(np.asarray(c, dtype=float))
    if c.size == 0:
        return np.array([0.0])
    m = np.max(np.abs(c))
    if m == 0:
        return np.array([0.0])
    idx = np.nonzero(np.abs(c) > 1e-12 * m)[0]
    return c[idx[0]:]


def poly_str(c, var="s"):
    """Pretty polynomial, e.g. 's^3 + 3s^2 + 2s'."""
    c = _trim(c)
    n = len(c) - 1
    terms = []
    for i, a in enumerate(c):
        p = n - i
        if abs(a) < 1e-12:
            continue
        sign = "−" if a < 0 else "+"
        aa = abs(a)
        if p == 0:
            body = fmt(aa)
        else:
            coef = "" if abs(aa - 1) < 1e-12 else fmt(aa)
            body = coef + (var if p == 1 else f"{var}^{p}")
        terms.append((sign, body))
    if not terms:
        return "0"
    s = ("−" if terms[0][0] == "−" else "") + terms[0][1]
    for sign, body in terms[1:]:
        s += f" {sign} {body}"
    return s


def compress(z, R0):
    """Radial compression used for DISPLAY only.

    |z| <= R0 is drawn true to scale; beyond R0 the radius becomes
    R0 * (2 - R0/|z|), so the whole far field fits in the ring R0..2R0 and
    'infinity' is the outer circle of radius 2R0.  The map is monotonic in
    the radius (an orientation-preserving homeomorphism that keeps -1+j0
    fixed), so the NUMBER OF ENCIRCLEMENTS of -1 is exactly preserved while
    the infinite-radius arcs become visible on screen.
    """
    z = np.asarray(z, dtype=complex)
    r = np.abs(z)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        f = np.where(r <= R0, r, R0 * (2.0 - R0 / np.maximum(r, 1e-300)))
        scale = np.where(r > 0, f / np.where(r > 0, r, 1.0), 1.0)
    return z * scale


# ======================================================================
# 2. Rational transfer functions + a SAFE expression parser (no eval)
# ======================================================================


class TF:
    """num(s)/den(s), polynomial coefficients highest power first."""

    def __init__(self, num, den=(1.0,)):
        num = _trim(num)
        den = _trim(den)
        if np.allclose(den, 0):
            raise ZeroDivisionError("Denominator is zero")
        lead = den[0]
        self.num = num / lead
        self.den = den / lead

    @staticmethod
    def _c(x):
        return x if isinstance(x, TF) else TF([float(x)], [1.0])

    def __add__(self, o):
        o = TF._c(o)
        return TF(np.polyadd(np.polymul(self.num, o.den), np.polymul(o.num, self.den)),
                  np.polymul(self.den, o.den))

    __radd__ = __add__

    def __neg__(self):
        return TF(-self.num, self.den)

    def __sub__(self, o):
        return self + (-TF._c(o))

    def __rsub__(self, o):
        return TF._c(o) + (-self)

    def __mul__(self, o):
        o = TF._c(o)
        return TF(np.polymul(self.num, o.num), np.polymul(self.den, o.den))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = TF._c(o)
        if np.allclose(o.num, 0):
            raise ZeroDivisionError("Division by zero in expression")
        return TF(np.polymul(self.num, o.den), np.polymul(self.den, o.num))

    def __rtruediv__(self, o):
        return TF._c(o) / self

    def __pow__(self, n):
        if isinstance(n, TF):
            raise ValueError("Exponent must be a number")
        if abs(n - round(n)) > 1e-12:
            raise ValueError("Powers of s must be integers")
        n = int(round(n))
        if abs(n) > 40:
            raise ValueError("Power too large")
        out = TF([1.0], [1.0])
        for _ in range(abs(n)):
            out = out * self
        return out if n >= 0 else TF([1.0], [1.0]) / out


def _prep(expr: str) -> str:
    e = expr.strip()
    for a, b in (("^", "**"), ("×", "*"), ("·", "*"), ("−", "-"), ("–", "-")):
        e = e.replace(a, b)
    # implicit multiplication: 2s -> 2*s, 2( -> 2*(, )( -> )*(, )s -> )*s
    e = re.sub(r"(?<=[0-9.)])\s*(?=[sK(])", "*", e)
    # s( -> s*(, K( -> K*(
    e = re.sub(r"(?<=\b[sK])\s*(?=\()", "*", e)
    return e


class _Eval(ast.NodeVisitor):
    def __init__(self, K):
        self.K = float(K)
        self.used_K = False

    def visit_Expression(self, n):
        return self.visit(n.body)

    def visit_Constant(self, n):
        if isinstance(n.value, (int, float)) and not isinstance(n.value, bool):
            return float(n.value)
        raise ValueError(f"Unsupported constant {n.value!r}")

    def visit_Name(self, n):
        if n.id == "s":
            return TF([1.0, 0.0], [1.0])
        if n.id == "K":
            self.used_K = True
            return self.K
        if n.id == "pi":
            return math.pi
        raise ValueError(f"Unknown symbol '{n.id}'. Use s for the Laplace variable and K for the gain.")

    def visit_UnaryOp(self, n):
        v = self.visit(n.operand)
        if isinstance(n.op, ast.USub):
            return -v
        if isinstance(n.op, ast.UAdd):
            return v
        raise ValueError("Unsupported unary operator")

    def visit_BinOp(self, n):
        a = self.visit(n.left)
        b = self.visit(n.right)
        op = n.op
        if isinstance(op, ast.Add):
            return a + b
        if isinstance(op, ast.Sub):
            return a - b
        if isinstance(op, ast.Mult):
            return a * b
        if isinstance(op, ast.Div):
            if not isinstance(b, TF) and b == 0:
                raise ZeroDivisionError("Division by zero in expression")
            return a / b
        if isinstance(op, ast.Pow):
            if isinstance(b, TF):
                raise ValueError("Exponent must be a number")
            if isinstance(a, TF):
                return a ** b
            v = a ** b
            if isinstance(v, complex):
                raise ValueError("Complex constant in expression")
            return float(v)
        raise ValueError("Unsupported operator (use + − * / ^)")

    def visit_Call(self, n):
        name = getattr(n.func, "id", "")
        if name == "exp":
            raise ValueError("For a time delay e^(−sT) use the 'Delay T' box instead of exp().")
        if name == "sqrt" and len(n.args) == 1:
            v = self.visit(n.args[0])
            if isinstance(v, TF) or v < 0:
                raise ValueError("sqrt() only of a non-negative number")
            return math.sqrt(v)
        raise ValueError(f"Function '{name}' is not supported")

    def generic_visit(self, n):
        raise ValueError(f"Unsupported syntax: {type(n).__name__}")


def parse_tf(expr: str, K: float = 1.0):
    """Parse e.g. 'K*(s+2)/(s*(s+1)*(s^2+2s+5))'.  If the symbol K does not
    appear, the whole expression is multiplied by K.  Returns (TF, used_K)."""
    if not expr or not expr.strip():
        raise ValueError("Enter G(s)H(s), e.g.  K/(s*(s+1)*(s+2))")
    try:
        tree = ast.parse(_prep(expr), mode="eval")
    except SyntaxError:
        raise ValueError("Could not read the expression. Example:  10*(s+2)/(s*(s+1)*(s^2+4s+8))")
    ev = _Eval(K)
    v = ev.visit(tree)
    tf = v if isinstance(v, TF) else TF([float(v)], [1.0])
    if not ev.used_K:
        tf = tf * float(K)
    return tf, ev.used_K


def cancel_common(tf: TF, tol=1e-6):
    """Cancel coincident pole/zero pairs; returns (tf, list_of_cancelled_roots)."""
    if len(tf.num) < 2 or len(tf.den) < 2:
        return tf, []
    z = list(np.roots(tf.num))
    p = list(np.roots(tf.den))
    cancelled = []
    for zi in list(z):
        for pj in p:
            if abs(zi - pj) <= tol * max(1.0, abs(pj)):
                z.remove(zi)
                p.remove(pj)
                cancelled.append(pj)
                break
    if not cancelled:
        return tf, []
    k = tf.num[0] / tf.den[0]
    num = k * np.real(np.poly(z)) if z else np.array([k])
    den = np.real(np.poly(p)) if p else np.array([1.0])
    return TF(num, den), cancelled


def _bisect(f, a, b, it=60):
    fa = f(a)
    for _ in range(it):
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def _mid_w(a, b):
    out = 0.5 * (a + b)
    safe_a = np.where(a > 0, a, 1.0)
    m = (a > 0) & (b / safe_a > 1.01)
    out[m] = np.sqrt(a[m] * b[m])
    return out


def _mid_lin(a, b):
    return 0.5 * (a + b)


# ======================================================================
# 3. The loop system:  L(s) = G(s)H(s) e^(-sT)
# ======================================================================


class LoopSystem:
    def __init__(self, tf: TF, T: float = 0.0):
        tf, self.cancelled = cancel_common(tf)
        if np.allclose(tf.num, 0):
            raise ValueError("G(s)H(s) is identically zero.")
        if len(tf.num) > len(tf.den):
            raise ValueError("G(s)H(s) must be proper: degree of numerator ≤ degree of denominator.")
        if T < 0:
            raise ValueError("Delay T must be ≥ 0.")
        self.tf, self.T = tf, float(T)
        self.zeros = (np.roots(tf.num) if len(tf.num) > 1 else np.zeros(0)).astype(complex)
        self.poles = (np.roots(tf.den) if len(tf.den) > 1 else np.zeros(0)).astype(complex)
        self.n, self.m = len(tf.den) - 1, len(tf.num) - 1
        self.rel = self.n - self.m
        self.k_hf = tf.num[0] / tf.den[0]

        def trailing(c):
            k = 0
            mx = np.max(np.abs(c))
            for a in c[::-1]:
                if abs(a) <= 1e-14 * mx:
                    k += 1
                else:
                    break
            return k

        self.n0p, self.n0z = trailing(tf.den), trailing(tf.num)
        self.type = self.n0p - self.n0z
        self.kdc = tf.num[len(tf.num) - 1 - self.n0z] / tf.den[len(tf.den) - 1 - self.n0p]

        def on_axis(p):
            return abs(p.real) <= 1e-6 * max(1.0, abs(p))

        self.axis_poles = [p for p in self.poles if on_axis(p)]
        self.rhp_poles = [p for p in self.poles if p.real > 0 and not on_axis(p)]
        self.rhp_zeros = [z for z in self.zeros if z.real > 0 and not on_axis(z)]
        self.P = len(self.rhp_poles)
        ws = sorted(abs(p.imag) for p in self.axis_poles if abs(p.imag) > 1e-9 and p.imag > 0)
        self.axis_w = []
        for w in ws:
            if not self.axis_w or abs(w - self.axis_w[-1]) > 1e-6 * w:
                self.axis_w.append(w)
        self.axis_order = {w: sum(1 for p in self.axis_poles if abs(p.imag - w) <= 1e-6 * w)
                           for w in self.axis_w}

        feats = [abs(r) for r in np.concatenate([self.poles, self.zeros]) if abs(r) > 1e-9]
        if self.T > 0:
            feats.append(1.0 / self.T)
        if not feats:
            feats = [1.0]
        self.fmin, self.fmax = min(feats), max(feats)
        self.w_lo, self.w_hi = self.fmin * 1e-3, self.fmax * 1e3
        anchors = ([0.0] if self.n0p > 0 else []) + self.axis_w
        gaps = list(np.diff(anchors)) if len(anchors) > 1 else []
        self.eps = 1e-3 * min([self.fmin] + gaps)
        self.min_phase = (self.P == 0 and not self.rhp_zeros and self.T == 0)

    # ---------------------------------------------------------------
    @classmethod
    def from_expr(cls, expr, K=1.0, T=0.0):
        tf, _ = parse_tf(expr, K)
        return cls(tf, T)

    def L(self, s):
        s = np.asarray(s, dtype=complex)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            v = np.polyval(self.tf.num, s) / np.polyval(self.tf.den, s)
            if self.T:
                v = v * np.exp(-s * self.T)
        return v

    def expr_str(self):
        num = poly_str(self.tf.num)
        den = poly_str(self.tf.den)
        d = f" · e^(−{fmt(self.T)}s)" if self.T else ""
        return f"({num}) / ({den}){d}"

    # ---------------------------------------------------------------
    def _refine(self, p, s_of, mid, max_pass=14, max_pts=24000):
        p = np.asarray(p, dtype=float)
        for _ in range(max_pass):
            s = s_of(p)
            Lv = self.L(s)
            with np.errstate(all="ignore"):
                F = 1 + Lv
                d1 = np.abs(np.angle(F[1:] / F[:-1]))
                big = np.maximum(np.abs(Lv[1:]), np.abs(Lv[:-1]))
                d2 = np.where(big > 0.02, np.abs(np.angle(Lv[1:] / Lv[:-1])), 0.0)
                rel = np.abs(np.diff(Lv)) / (np.abs(Lv[1:]) + np.abs(Lv[:-1]) + 0.3)
            bad = (np.nan_to_num(d1) > 0.12) | (np.nan_to_num(d2) > 0.12) | (np.nan_to_num(rel) > 0.02)
            if not bad.any() or p.size >= max_pts:
                break
            i = np.nonzero(bad)[0]
            p = np.sort(np.concatenate([p, mid(p[i], p[i + 1])]))
        s = s_of(p)
        return p, s, self.L(s)

    def _axis_piece(self, a, b, pole_a=None, pole_b=None):
        if b <= a:
            return np.array([a]), self.L(np.array([1j * a]))
        if a <= 0:
            wl = min(self.w_lo, b / 10.0)
            npts = int(250 * math.log10(b / wl)) + 50
            base = np.concatenate([[0.0], np.logspace(math.log10(wl), math.log10(b), npts)])
        else:
            npts = int(250 * math.log10(b / a)) + 50
            base = np.logspace(math.log10(a), math.log10(b), npts)
        extra = []
        if pole_a is not None:
            extra.append(pole_a + self.eps * np.logspace(0, 3, 90))
        if pole_b is not None:
            extra.append(pole_b - self.eps * np.logspace(0, 3, 90))
        p = np.unique(np.concatenate([base] + extra))
        p = p[(p >= a) & (p <= b)]
        p, _, Lv = self._refine(p, lambda w: 1j * w, _mid_w)
        return p, Lv

    def _indent_piece(self, center):
        t = np.linspace(0, 1, 301)
        s_of = lambda t: center + self.eps * np.exp(1j * (-np.pi / 2 + np.pi * t))
        _, s, Lv = self._refine(t, s_of, _mid_lin)
        return s, Lv

    def _arc_piece(self, R):
        t = np.linspace(0, 1, 301)
        s_of = lambda t: R * np.exp(1j * (np.pi / 2 - np.pi * t))
        _, s, Lv = self._refine(t, s_of, _mid_lin, max_pts=8000)
        return s, Lv

    # ---------------------------------------------------------------
    def nyquist(self):
        """Full Nyquist analysis.  Returns a SimpleNamespace with the contour
        pieces (in clockwise contour order), N, Z, crossings and margins."""
        eps, R = self.eps, self.w_hi
        pieces = []
        a = eps if self.n0p > 0 else 0.0
        prev_pole = None
        for wk in self.axis_w:
            pieces.append(("axis", a, wk - eps, prev_pole, wk))
            pieces.append(("indent", wk))
            a = wk + eps
            prev_pole = wk
        pieces.append(("axis", a, R, prev_pole, None))

        pos = []
        for pc in pieces:
            if pc[0] == "axis":
                w, Lv = self._axis_piece(pc[1], pc[2], pc[3], pc[4])
                pos.append(dict(kind="pos", w=w, s=1j * w, L=Lv))
            else:
                s, Lv = self._indent_piece(1j * pc[1])
                pos.append(dict(kind="indent", w0=pc[1], s=s, L=Lv))
        origin = None
        if self.n0p > 0:
            s, Lv = self._indent_piece(0j)
            origin = dict(kind="indent0", s=s, L=Lv)
        s_arc, L_arc = self._arc_piece(R)
        arc = dict(kind="arc", s=s_arc, L=L_arc)

        neg = []
        for p in reversed(pos):
            d = dict(kind="neg" if p["kind"] == "pos" else "indent",
                     s=np.conj(p["s"])[::-1], L=np.conj(p["L"])[::-1])
            if "w" in p:
                d["w"] = -p["w"][::-1]
            neg.append(d)
        contour = neg + ([origin] if origin else []) + pos + [arc]
        Lall = np.concatenate([c["L"] for c in contour])
        F = 1 + Lall
        min_d = float(np.nanmin(np.abs(F)))
        with np.errstate(all="ignore"):
            dang = np.angle(np.r_[F[1:], F[:1]] / F)
        wind = float(np.nansum(dang) / (2 * np.pi))
        marginal = min_d < 1e-6
        N = int(round(-wind))
        Z = self.P + N

        r = SimpleNamespace(contour=contour, Lclosed=Lall, N=N, Z=Z, P=self.P,
                            wind_raw=-wind, marginal=marginal, min_dist=min_d)
        self._crossings(r, [p for p in pos if p["kind"] == "pos"])

        # closed-loop check from the characteristic polynomial (no delay only)
        r.char = None
        if self.T == 0:
            char = np.polyadd(self.tf.den, self.tf.num)
            rts = np.roots(char) if len(_trim(char)) > 1 else np.zeros(0)
            tol = lambda z: 1e-7 * max(1.0, abs(z))
            r.char = char
            r.cl_poles = rts
            r.Z_poly = int(sum(1 for z in rts if z.real > tol(z)))
            r.axis_poly = int(sum(1 for z in rts if abs(z.real) <= tol(z)))
            if r.axis_poly:
                r.marginal = True

        # low-frequency real-part asymptote for type-1 systems
        r.asym = None
        if self.type == 1:
            r.asym = float(self.L(1j * self.w_lo * 1e-4).real)

        # display radius R0
        # true-scale zone: big enough for -1 and every real-axis crossing (what decides N)
        cands = [1.0] + [abs(c["L"].real) for c in r.real_x]
        if self.type <= 0 and not self.axis_w:
            cands.append(float(np.nanmax(np.abs(np.concatenate([p["L"] for p in pos if p["kind"] == "pos"])))))
        r.R0 = max(1.5, 1.25 * max(cands))
        r.has_far = bool(self.n0p > 0 or self.axis_w)
        return r

    def _crossings(self, r, axis_pieces):
        real_x, imag_x, gain_x = [], [], []
        for p in axis_pieces:
            w, Lv = p["w"], p["L"]
            if w.size < 2:
                continue
            for arr, kind in ((Lv.imag, "re"), (Lv.real, "im"), (np.abs(Lv) - 1.0, "gc")):
                with np.errstate(invalid="ignore"):
                    sc = np.nonzero(arr[:-1] * arr[1:] < 0)[0]
                for i in sc[:40]:
                    if kind == "re":
                        f = lambda ww: self.L(1j * ww).imag
                    elif kind == "im":
                        f = lambda ww: self.L(1j * ww).real
                    else:
                        f = lambda ww: abs(self.L(1j * ww)) - 1.0
                    wc = _bisect(f, w[i], w[i + 1])
                    val = complex(self.L(1j * wc))
                    if not np.isfinite(val):
                        continue
                    item = dict(w=wc, L=val)
                    if kind == "re":
                        if abs(val) > 1e-4:
                            real_x.append(item)
                    elif kind == "im":
                        if abs(val) > 1e-4:
                            imag_x.append(item)
                    else:
                        item["pm"] = wrap180(math.degrees(cmath_phase(val)) + 180.0)
                        gain_x.append(item)
        real_x.sort(key=lambda d: d["w"])
        imag_x.sort(key=lambda d: d["w"])
        gain_x.sort(key=lambda d: d["w"])
        phase_x = []
        for c in real_x:
            if c["L"].real < 0:
                gm = -1.0 / c["L"].real
                phase_x.append(dict(w=c["w"], L=c["L"], gm=gm, gm_db=20 * math.log10(gm)))
        r.real_x, r.imag_x, r.gain_x, r.phase_x = real_x[:12], imag_x[:12], gain_x, phase_x
        r.gm = min(phase_x, key=lambda d: abs(d["gm_db"])) if phase_x else None
        r.pm = min(gain_x, key=lambda d: abs(d["pm"])) if gain_x else None

    # ---------------------------------------------------------------
    def endpoints(self):
        n, k = self.type, self.kdc
        ang0 = (0.0 if k > 0 else -180.0) - 90.0 * n
        if n > 0:
            start = f"|L| → ∞ along {ang_str(ang0)}"
        elif n == 0:
            start = f"L(j0) = {fmt(k)}  (a finite point on the {'positive' if k > 0 else 'negative'} real axis)"
        else:
            start = f"starts at the origin, leaving along {ang_str(ang0)}"
        angI = (0.0 if self.k_hf > 0 else -180.0) - 90.0 * self.rel
        if self.rel > 0 and self.T > 0:
            end = "spirals into the origin (the delay keeps adding −ωT of phase)"
        elif self.rel > 0:
            end = f"L → 0, entering the origin along {ang_str(angI)}   [−90° × (n − m) = −90° × {self.rel}]"
        else:
            end = f"L(j∞) = {fmt(self.k_hf)} (biproper: n = m)"
        return start, end, ang0, angI

    def bode(self, n=1600):
        lo = self.fmin / 100.0
        hi = self.fmax * 100.0
        w = np.logspace(math.log10(lo), math.log10(hi), n)
        for wk in self.axis_w:
            w = w[np.abs(w - wk) > 1e-7 * wk]
        Lv = self.L(1j * w)
        mag = 20 * np.log10(np.maximum(np.abs(Lv), 1e-300))
        ph = np.degrees(np.unwrap(np.angle(Lv)))
        phi0 = (0.0 if self.kdc > 0 else -180.0) - 90.0 * self.type
        ph += 360.0 * round((phi0 - ph[0]) / 360.0)
        corners = []
        for kind, roots, sgn in (("pole", self.poles, -1), ("zero", self.zeros, +1)):
            for rt in roots:
                if abs(rt) <= 1e-9:
                    continue
                if abs(rt.imag) > 1e-9 * max(1.0, abs(rt)):
                    if rt.imag > 0:
                        wn = abs(rt)
                        corners.append(dict(w=wn, order=2 * sgn, kind=f"complex {kind} pair",
                                            zeta=-rt.real / wn, root=rt))
                else:
                    corners.append(dict(w=abs(rt), order=sgn, kind=f"real {kind}", zeta=None, root=rt))
        corners.sort(key=lambda c: c["w"])
        asym = 20 * math.log10(abs(self.kdc)) - 20 * self.type * np.log10(w)
        for c in corners:
            asym = asym + c["order"] * 20 * np.log10(np.maximum(w / c["w"], 1.0))
        return SimpleNamespace(w=w, L=Lv, mag=mag, phase=ph, asym=asym, corners=corners)


def cmath_phase(z):
    return math.atan2(z.imag, z.real)


# ======================================================================
# 4. Stability versus K
# ======================================================================


def _is_linear_in_K(expr, T):
    try:
        t1, _ = parse_tf(expr, 1.0)
        t2, _ = parse_tf(expr, 2.0)
    except Exception:
        return False
    s = np.array([0.3 + 0.7j, 1.1 + 2.3j, -0.4 + 1.9j, 2.5 + 0.2j])
    with np.errstate(all="ignore"):
        v1 = np.polyval(t1.num, s) / np.polyval(t1.den, s)
        v2 = np.polyval(t2.num, s) / np.polyval(t2.den, s)
    return bool(np.all(np.abs(v2 - 2 * v1) <= 1e-8 * (1 + np.abs(v2))))


def k_sweep(expr, T=0.0, kmin=1e-3, kmax=1e5, n=420):
    """Number of closed-loop RHP poles Z(K) for K in [kmin, kmax]."""
    linear = _is_linear_in_K(expr, T)
    out = SimpleNamespace(ok=False, linear=linear, msg="", Ks=None, Z=None,
                          intervals=[], crit=[], base=None, base_res=None)
    if T == 0:
        def Zfun(K):
            tf, _ = parse_tf(expr, K)
            tf, _ = cancel_common(tf)
            ch = np.polyadd(tf.den, tf.num)
            ch = _trim(ch)
            if len(ch) < 2:
                return 0
            r = np.roots(ch)
            tol = [1e-7 * max(1.0, abs(z)) for z in r]
            rhp = sum(1 for z, t in zip(r, tol) if z.real > t)
            axis = sum(1 for z, t in zip(r, tol) if abs(z.real) <= t)
            return rhp + (0.5 if axis else 0.0)   # 0.5 marks 'marginal' (poles on jω-axis)
        out.method = "roots of the characteristic equation 1 + G(s)H(s) = 0"
    elif linear:
        base = LoopSystem.from_expr(expr, 1.0, T)
        bres = base.nyquist()
        Lc = bres.Lclosed
        # -1/K very close to the origin cannot be resolved against the delay spiral: cap K
        peak = float(np.nanmax(np.abs(Lc[np.isfinite(Lc)])))
        kmax = min(kmax, 30.0 / max(peak, 1e-12))
        kmin = min(kmin, kmax / 1e3)

        def Zfun(K):
            F = Lc + 1.0 / K
            with np.errstate(all="ignore"):
                d = np.angle(np.r_[F[1:], F[:1]] / F)
            return base.P + int(round(-np.nansum(d) / (2 * np.pi)))
        out.method = f"winding of L₁(jω) around −1/K (Nyquist, with delay; K ≤ {fmt(kmax)})"
    else:
        out.msg = ("With a time delay, the K-sweep needs K to appear as an overall gain "
                   "(e.g. K/(s+1)). Rewrite the expression or set the delay to 0.")
        return out

    Ks = np.logspace(math.log10(kmin), math.log10(kmax), n)
    try:
        Z = np.array([Zfun(K) for K in Ks])
    except Exception as e:  # noqa: BLE001
        out.msg = f"Sweep failed: {e}"
        return out
    crit = []
    for i in np.nonzero(np.diff(Z) != 0)[0]:
        a, b = math.log10(Ks[i]), math.log10(Ks[i + 1])
        za = Z[i]
        for _ in range(40):
            m = 0.5 * (a + b)
            if Zfun(10 ** m) == za:
                a = m
            else:
                b = m
        crit.append(10 ** (0.5 * (a + b)))
    # stable intervals
    intervals = []
    i = 0
    while i < len(Ks):
        if Z[i] == 0:
            j = i
            while j + 1 < len(Ks) and Z[j + 1] == 0:
                j += 1
            lo = None if i == 0 else next((c for c in crit if Ks[i - 1] <= c <= Ks[i]), Ks[i])
            hi = None if j == len(Ks) - 1 else next((c for c in crit if Ks[j] <= c <= Ks[j + 1]), Ks[j])
            intervals.append((lo, hi))
            i = j + 1
        else:
            i += 1
    out.ok, out.Ks, out.Z, out.crit, out.intervals = True, Ks, Z, crit, intervals
    out.kmin, out.kmax = kmin, kmax
    if linear:
        try:
            out.base = LoopSystem.from_expr(expr, 1.0, T)
            out.base_res = out.base.nyquist()
        except Exception:  # noqa: BLE001
            out.base = None
    return out


def interval_str(iv, kmin, kmax):
    lo, hi = iv
    if lo is None and hi is None:
        return f"stable for every K in [{fmt(kmin)}, {fmt(kmax)}]  (i.e. all K > 0 tested)"
    if lo is None:
        return f"0 < K < {fmt(hi)}"
    if hi is None:
        return f"K > {fmt(lo)}"
    return f"{fmt(lo)} < K < {fmt(hi)}"


# ======================================================================
# 5. Argument principle helper
# ======================================================================


def contour_points(shape, c, r, n=1600):
    """Clockwise closed contour.  shape: 'circle' or 'D' (right half, radius r)."""
    if shape == "circle":
        th = np.linspace(0, 2 * np.pi, n, endpoint=False)
        return c + r * np.exp(-1j * th)
    m = n // 2
    up = 1j * np.linspace(-r, r, m, endpoint=False)
    th = np.linspace(np.pi / 2, -np.pi / 2, n - m, endpoint=False)
    return np.concatenate([up, r * np.exp(1j * th)])


def inside(shape, c, r, pts):
    pts = np.atleast_1d(pts)
    if shape == "circle":
        return np.abs(pts - c) < r
    return (pts.real > 0) & (np.abs(pts) < r)


# ======================================================================
# 6. GATE-style question generator
# ======================================================================

QUIZ_TOPICS = [
    "All topics (mixed PYQ style)",
    "Encirclements & Z = P + N",
    "Stability from a Nyquist plot",
    "Identify the polar plot",
    "Real-axis crossing & gain margin",
    "Phase margin",
    "Range of K for stability",
    "Start / end of the plot (system type)",
]


@dataclass
class Question:
    topic: str
    text: str
    options: list
    answer: int
    explanation: str
    plot: str = "none"          # 'none' | 'nyquist' | 'polar4'
    systems: list = field(default_factory=list)  # [(expr, K, T)]
    load: tuple = None          # (expr, K, T) to open in the analyzer


def _mcq(correct, distractors, f=str):
    opts = [f(correct)]
    for d in distractors:
        t = f(d)
        if t not in opts:
            opts.append(t)
        if len(opts) == 4:
            break
    k = 1
    while len(opts) < 4 and k < 200:
        t = f(correct + k) if isinstance(correct, (int, float)) else f"None of these ({k})"
        if t not in opts:
            opts.append(t)
        k += 1
    first = opts[0]
    random.shuffle(opts)
    return opts, opts.index(first)


def _fam_type1():
    a, b = sorted(random.sample([1, 2, 3, 4, 5, 10], 2))
    K = random.choice([1, 2, 5, 10, 20])
    return dict(fam=1, a=a, b=b, K=K, expr=f"{K}/(s*(s+{a})*(s+{b}))",
                pretty=f"{K} / [s(s+{a})(s+{b})]")


def _fam_type0():
    a, b, c = sorted(random.sample([1, 2, 3, 4, 5], 3))
    K = random.choice([5, 10, 20, 50, 100])
    return dict(fam=0, a=a, b=b, c=c, K=K, expr=f"{K}/((s+{a})*(s+{b})*(s+{c}))",
                pretty=f"{K} / [(s+{a})(s+{b})(s+{c})]")


def q_concept():
    while True:
        P = random.choice([0, 1, 1, 2, 2, 3])
        n = random.choice([0, 1, 2])
        cw = random.random() < 0.5
        N = n if cw else -n
        Z = P + N
        if Z >= 0:
            break
    d = "clockwise" if cw else "counter-clockwise"
    variant = random.random()
    if variant < 0.6:
        text = (f"The open-loop transfer function G(s)H(s) of a unity-feedback system has {P} pole(s) "
                f"in the right half of the s-plane and none on the jω-axis. Its complete Nyquist plot "
                f"encircles the point (−1 + j0) {n} time(s) in the {d} direction.\n\n"
                f"The number of closed-loop poles in the right half s-plane is:")
        opts, ans = _mcq(Z, [P - N, abs(N), P, Z + 1, Z + 2, max(Z - 1, 0)])
        expl = (f"Nyquist criterion:  Z = P + N, where N = net CLOCKWISE encirclements of −1 + j0.\n"
                f"Here P = {P}, and {n} {d} encirclement(s) ⇒ N = {N:+d}.\n"
                f"Z = {P} + ({N}) = {Z}.\n"
                f"⇒ {'The closed loop is STABLE.' if Z == 0 else f'{Z} closed-loop pole(s) in the RHP ⇒ UNSTABLE.'}\n\n"
                "Trap: some books define N as counter-clockwise encirclements and write Z = P − N. "
                "Both give the same answer — just stay consistent with ONE convention.")
    else:
        text = (f"An open-loop system has P = {P} pole(s) in the right half s-plane (none on the jω-axis). "
                f"For the CLOSED loop to be stable, the Nyquist plot of G(s)H(s) must encircle −1 + j0:")
        correct = "Not at all" if P == 0 else f"{P} time(s) counter-clockwise"
        wrong = [f"{P} time(s) clockwise" if P else "Once clockwise",
                 f"{P + 1} time(s) counter-clockwise", "Not at all" if P else "Once counter-clockwise",
                 f"{max(P - 1, 1)} time(s) clockwise"]
        opts, ans = _mcq(correct, wrong)
        expl = (f"Stability needs Z = 0.  Z = P + N ⇒ N = −P = {-P}.\n"
                f"A negative N means counter-clockwise encirclements, so the plot must encircle −1 + j0 "
                f"{'zero times' if P == 0 else f'{P} time(s) counter-clockwise'}.\n"
                "Open-loop UNSTABLE systems can still be closed-loop stable — that is exactly what the "
                "counter-clockwise encirclements tell you.")
    return Question(QUIZ_TOPICS[1], text, opts, ans, expl)


_FROM_PLOT_POOL = [
    ("K/(s*(s+1)*(s+2))", [2, 4, 10, 15]),
    ("K*(s+1)/(s*(s-1))", [0.5, 2, 5]),
    ("K/(s^2*(s+1))", [1, 5]),
    ("K*(s+3)/((s-1)*(s+5))", [1, 4, 10]),
    ("K/((s+1)*(s+2)*(s+3))", [20, 100, 200]),
    ("K*(s+2)/((s+1)*(s-1))", [0.25, 2]),
    ("K/((s-1)*(s+2)*(s+3))", [3, 8, 20]),
    ("K*(s+2)/(s*(s+1)*(s+5))", [5, 60]),
]


def q_from_plot():
    for _ in range(30):
        expr, ks = random.choice(_FROM_PLOT_POOL)
        K = random.choice(ks)
        sysm = LoopSystem.from_expr(expr, K)
        r = sysm.nyquist()
        if r.marginal or not (0 <= r.Z <= 3) or (r.char is not None and r.Z != r.Z_poly):
            continue
        text = (f"The COMPLETE Nyquist plot (ω from −∞ to +∞, including the arcs from indentations) of a "
                f"loop transfer function G(s)H(s) is shown on the right.  The open-loop transfer function "
                f"has P = {sysm.P} pole(s) in the right-half s-plane.\n\n"
                f"How many closed-loop poles lie in the right-half s-plane?")
        opts = ["0", "1", "2", "3"]
        ans = opts.index(str(r.Z))
        d = "clockwise" if r.N > 0 else "counter-clockwise"
        expl = (f"Count the net encirclements of −1 + j0 (red ✕) following the arrows:\n"
                f"  N = {r.N:+d}  ({abs(r.N)} {d} encirclement(s))" + ("" if r.N else "  (no net encirclement)") + "\n"
                f"Z = P + N = {sysm.P} + ({r.N}) = {r.Z}  ⇒  "
                f"{'closed loop STABLE' if r.Z == 0 else 'closed loop UNSTABLE'}.\n\n"
                f"(The plot was of  G(s)H(s) = {expr.replace('K', fmt(K))}.)\n"
                "Tip: draw a ray from −1 + j0 to infinity and count signed crossings of the curve: "
                "clockwise crossing = +1, counter-clockwise = −1.")
        return Question(QUIZ_TOPICS[2], text, opts, ans, expl, plot="nyquist",
                        systems=[(expr, K, 0.0)], load=(expr, K, 0.0))
    return q_concept()


_POLAR_POOL = [
    ("1/(s+1)", "Type 0, 1st order: semicircle in the 4th quadrant from 1 to the origin (ends at −90°)."),
    ("1/((s+1)*(s+2))", "Type 0, 2nd order: starts at 0.5 on the real axis, passes through the 4th and 3rd quadrants, ends at −180°; never crosses the negative real axis."),
    ("6/((s+1)*(s+2)*(s+3))", "Type 0, 3rd order: starts at 1, crosses the negative real axis (at −0.1) and enters the origin from −270°."),
    ("1/(s*(s+1))", "Type 1, 2nd order: starts at ∞ along −90° with an asymptote Re = −1, ends at the origin along −180°."),
    ("2/(s*(s+1)*(s+2))", "Type 1, 3rd order: starts at ∞ along −90°, crosses the negative real axis at −1/3, ends at −270°."),
    ("1/(s^2*(s+1))", "Type 2, 3rd order: starts at ∞ along −180°, stays in the 2nd quadrant, ends at −270°."),
    ("(1-s)/(1+s)", "All-pass (non-minimum phase): |L| = 1 always, a semicircle from +1 through −j to −1."),
    ("5*(s+0.2)/(s*(s+1)*(s+2))", "Type 1 with a zero: starts at ∞ along −90°, the zero adds phase lead; ends at −180° (n − m = 2)."),
    ("1/(s*(s+1)*(s+2)*(s+3))", "Type 1, 4th order: starts at ∞ along −90°, crosses both real and imaginary axes, ends at −360°."),
]


def q_identify():
    picks = random.sample(range(len(_POLAR_POOL)), 4)
    correct = picks[0]
    order = picks[:]
    random.shuffle(order)
    letters = ["(A)", "(B)", "(C)", "(D)"]
    expr, desc = _POLAR_POOL[correct]
    ans = order.index(correct)
    pretty = expr.replace("*", "·")
    text = (f"Which of the polar plots (ω from 0⁺ to +∞) shown on the right belongs to\n\n"
            f"        G(s)H(s) = {pretty}  ?\n\n"
            "Check: (1) where it starts as ω → 0⁺ (system type), (2) the angle at which it ends "
            "(−90° × (n − m)), (3) whether it crosses the negative real axis.")
    expl = (f"Correct: {letters[ans]}.\n{desc}\n\nThe other plots were:\n" +
            "\n".join(f"  {letters[i]}  {_POLAR_POOL[k][0].replace('*', '·')}" for i, k in enumerate(order) if k != correct))
    return Question(QUIZ_TOPICS[3], text, letters, ans, expl, plot="polar4",
                    systems=[(_POLAR_POOL[k][0], 1.0, 0.0) for k in order], load=(expr, 1.0, 0.0))


def q_crossing_gm():
    f = random.choice([_fam_type1, _fam_type0])()
    K = f["K"]
    if f["fam"] == 1:
        a, b = f["a"], f["b"]
        wpc = math.sqrt(a * b)
        x = -K / (a * b * (a + b))
        deriv = (f"L(jω) = {K} / [jω(jω+{a})(jω+{b})].  Denominator = −{a + b}ω² + jω({a * b} − ω²).\n"
                 f"Im = 0  ⇒  ω²_pc = {a}·{b} = {a * b}  ⇒  ω_pc = {fmt(wpc)} rad/s.\n"
                 f"Then L(jω_pc) = −{K} / ({a}·{b}·({a}+{b})) = {fmt(x)}.")
    else:
        a, b, c = f["a"], f["b"], f["c"]
        s1, s2, s3 = a + b + c, a * b + b * c + c * a, a * b * c
        wpc = math.sqrt(s2)
        x = K / (s3 - s1 * s2)
        deriv = (f"Denominator = s³ + {s1}s² + {s2}s + {s3}.  At s = jω: ({s3} − {s1}ω²) + jω({s2} − ω²).\n"
                 f"Im = 0  ⇒  ω²_pc = {s2}  ⇒  ω_pc = {fmt(wpc)} rad/s.\n"
                 f"Real part = {s3} − {s1}·{s2} = {s3 - s1 * s2}  ⇒  L(jω_pc) = {K}/({s3 - s1 * s2}) = {fmt(x)}.")
    gm = -1 / x
    gm_db = 20 * math.log10(gm)
    sel = random.random()
    if sel < 0.4:
        text = (f"For the open-loop transfer function  G(s)H(s) = {f['pretty']}, the polar (Nyquist) plot "
                f"intersects the negative real axis at:")
        opts, ans = _mcq(round(x, 4), [round(2 * x, 4), round(x / 2, 4), round(-K / (f.get('a', 1) * f.get('b', 1)), 4),
                                       round(3 * x, 4), round(x * 1.5, 4)], lambda v: fmt(v))
    elif sel < 0.7:
        text = (f"The gain margin (in dB) of the unity-feedback system with  G(s) = {f['pretty']}  is "
                f"approximately:")
        opts, ans = _mcq(round(gm_db, 2), [round(-gm_db, 2), round(gm_db + 6.02, 2), round(gm_db - 6.02, 2),
                                          round(2 * gm_db, 2), round(gm_db + 3, 2)], lambda v: f"{fmt(v, 3)} dB")
    else:
        text = f"The phase-crossover frequency of  G(s)H(s) = {f['pretty']}  is:"
        opts, ans = _mcq(round(wpc, 3), [round(wpc * 2, 3), round(wpc / 2, 3), round(wpc ** 2, 3),
                                         round(math.sqrt(wpc), 3)], lambda v: f"{fmt(v)} rad/s")
    expl = (deriv + f"\n\nGain margin GM = 1/|L(jω_pc)| = {fmt(gm)}  =  20·log₁₀({fmt(gm)}) = {fmt(gm_db)} dB."
            f"\nCritical gain: the plot would pass through −1 if K were multiplied by {fmt(gm)}, i.e. K_crit = {fmt(K * gm)}."
            f"\n{'GM > 1 (positive dB) ⇒ stable (minimum-phase, open-loop stable system).' if gm > 1 else 'GM < 1 (negative dB) ⇒ unstable.'}")
    return Question(QUIZ_TOPICS[4], text, opts, ans, expl, systems=[(f["expr"], 1.0, 0.0)],
                    load=(f["expr"], 1.0, 0.0))


def q_phase_margin():
    a = random.choice([1, 2, 4, 5, 10])
    K = random.choice([1, 2, 5, 10, 20, 50])
    w2 = (-a * a + math.sqrt(a ** 4 + 4 * K * K)) / 2
    wgc = math.sqrt(w2)
    pm = math.degrees(math.atan(a / wgc))
    expr = f"{K}/(s*(s+{a}))"
    text = (f"For the unity-feedback system with open-loop transfer function  G(s) = {K} / [s(s+{a})], "
            f"the phase margin is approximately:")
    opts, ans = _mcq(round(pm, 1), [round(90 - pm, 1), round(pm + 12, 1), round(max(pm - 12, 2), 1),
                                    round(180 - pm, 1), round(pm / 2, 1)], lambda v: f"{fmt(v, 3)}°")
    expl = (f"|G(jω)| = {K} / (ω·√(ω² + {a * a})) = 1  ⇒  ω⁴ + {a * a}ω² − {K * K} = 0\n"
            f"⇒ ω²_gc = [−{a * a} + √({a ** 4} + {4 * K * K})]/2 = {fmt(w2)}  ⇒  ω_gc = {fmt(wgc)} rad/s.\n"
            f"∠G(jω_gc) = −90° − tan⁻¹(ω_gc/{a}) = {fmt(-90 - math.degrees(math.atan(wgc / a)))}°.\n"
            f"PM = 180° + ∠G(jω_gc) = {fmt(pm)}°   (= tan⁻¹({a}/ω_gc)).\n"
            "A 2nd-order type-1 system has GM = ∞ (phase never reaches −180°), so PM is the useful margin.")
    return Question(QUIZ_TOPICS[5], text, opts, ans, expl, systems=[(expr, 1.0, 0.0)], load=(expr, 1.0, 0.0))


def q_k_range():
    c = random.random()
    if c < 0.4:
        a, b = sorted(random.sample([1, 2, 3, 4, 5, 10], 2))
        Kc = a * b * (a + b)
        expr = f"K/(s*(s+{a})*(s+{b}))"
        text = f"The range of K (> 0) for which the unity-feedback system with G(s) = K / [s(s+{a})(s+{b})] is stable:"
        opts, ans = _mcq(f"0 < K < {Kc}", [f"0 < K < {a * b}", f"0 < K < {a + b}", f"K > {Kc}", f"0 < K < {Kc // 2 or 1}",
                                          f"0 < K < {2 * Kc}"])
        expl = (f"Nyquist: L(jω_pc) = −K/({a}·{b}·{a + b}) = −K/{Kc} at ω_pc = √{a * b}.\n"
                f"Stability (P = 0) needs no encirclement of −1 ⇒ K/{Kc} < 1 ⇒ 0 < K < {Kc}.\n"
                f"(Routh check: s³ + {a + b}s² + {a * b}s + K ⇒ {a + b}·{a * b} > K.)")
    elif c < 0.75:
        a, b, cc = sorted(random.sample([1, 2, 3, 4, 5], 3))
        s1, s2, s3 = a + b + cc, a * b + b * cc + cc * a, a * b * cc
        Kc = s1 * s2 - s3
        expr = f"K/((s+{a})*(s+{b})*(s+{cc}))"
        text = f"The range of K (> 0) for closed-loop stability of G(s)H(s) = K / [(s+{a})(s+{b})(s+{cc})]:"
        opts, ans = _mcq(f"0 < K < {Kc}", [f"0 < K < {s1 * s2}", f"0 < K < {s3}", f"K > {Kc}", f"0 < K < {Kc + s3}"])
        expl = (f"Characteristic equation: s³ + {s1}s² + {s2}s + ({s3} + K) = 0.\n"
                f"Nyquist: the plot crosses the negative real axis at K/({s3} − {s1}·{s2}) = −K/{Kc} (ω_pc = √{s2}).\n"
                f"No encirclement of −1 ⇒ K/{Kc} < 1 ⇒ 0 < K < {Kc}.")
    else:
        a = random.choice([1, 2, 3])
        cc = random.choice([1, 2, 4, 5])
        expr = f"K*(s+{cc})/(s*(s-{a}))"
        text = (f"G(s)H(s) = K(s+{cc}) / [s(s−{a})] is open-loop UNSTABLE (P = 1). "
                f"The closed loop is stable for:")
        opts, ans = _mcq(f"K > {a}", [f"0 < K < {a}", f"K > {cc}", f"K > {a * cc}", f"K > {a + cc}"])
        expl = (f"Characteristic equation: s² + (K − {a})s + {cc}K = 0 ⇒ stable iff K > {a}.\n"
                f"Nyquist view: P = 1, so we need N = −1 (one counter-clockwise encirclement of −1). "
                f"That happens only once the plot's negative-real-axis crossing goes beyond −1, i.e. K > {a}.\n"
                "Lesson: an open-loop unstable system can be closed-loop stable!")
    return Question(QUIZ_TOPICS[6], text, opts, ans, expl, systems=[(expr, 1.0, 0.0)], load=(expr, 1.0, 0.0))


def q_start_end():
    n = random.choice([0, 1, 1, 2, 2, 3])
    q = random.choice([1, 2, 3])
    zz = random.choice([0, 0, 1]) if q >= 2 else 0
    poles = random.sample([1, 2, 3, 4, 5, 10], q)
    zero = random.choice([0.5, 6, 8]) if zz else None
    num = f"(s+{zero})" if zero else "1"
    den = ("s" if n == 1 else f"s^{n}" if n > 1 else "") + "".join(f"(s+{p})" for p in poles)
    pretty = f"10{num if zero else ''} / [{den}]"
    expr = f"10*{num}/(" + ("*".join(([f"s^{n}"] if n else []) + [f"(s+{p})" for p in poles])) + ")"
    r = n + q - zz
    if random.random() < 0.5:
        text = f"As ω → 0⁺, the polar plot of  G(s)H(s) = {pretty}  starts:"
        names = {0: "At a finite point on the positive real axis",
                 1: "At infinity, asymptotic to the −90° direction",
                 2: "At infinity, along the −180° direction",
                 3: "At infinity, along the −270° direction (+90°)"}
        correct = names[n]
        opts, ans = _mcq(correct, [v for k, v in names.items() if k != n] + ["At the origin"])
        expl = (f"Low-frequency rule: L(jω) ≈ K_dc /(jω)^type.  Type = number of poles at s = 0 = {n}.\n"
                "Type 0 → finite point K_dc on the real axis; Type 1 → ∞ ∠−90°; Type 2 → ∞ ∠−180°; Type 3 → ∞ ∠−270°.\n"
                "Integrators (poles at the origin) make the magnitude infinite at ω → 0⁺ and also create the "
                "infinite-radius arcs in the complete Nyquist plot.")
    else:
        text = f"As ω → ∞, the polar plot of  G(s)H(s) = {pretty}  terminates at:"
        correct = f"The origin, tangent to {fmt(-90 * r)}°"
        opts, ans = _mcq(correct, [f"The origin, tangent to {fmt(-90 * k)}°" for k in (1, 2, 3, 4, 5) if k != r] +
                         ["A finite point on the negative real axis"])
        expl = (f"High-frequency rule: L(jω) ≈ K/(jω)^(n−m), so |L| → 0 and ∠L → −90°·(n − m).\n"
                f"Here n (poles) = {n + q}, m (zeros) = {zz}, so n − m = {r} ⇒ it enters the origin along "
                f"{fmt(-90 * r)}°  ({ang_str(-90 * r)}).")
    return Question(QUIZ_TOPICS[7], text, opts, ans, expl, systems=[(expr, 1.0, 0.0)], load=(expr, 1.0, 0.0))


_GENERATORS = {
    QUIZ_TOPICS[1]: q_concept,
    QUIZ_TOPICS[2]: q_from_plot,
    QUIZ_TOPICS[3]: q_identify,
    QUIZ_TOPICS[4]: q_crossing_gm,
    QUIZ_TOPICS[5]: q_phase_margin,
    QUIZ_TOPICS[6]: q_k_range,
    QUIZ_TOPICS[7]: q_start_end,
}


def make_question(topic):
    if topic not in _GENERATORS:
        topic = random.choice(list(_GENERATORS))
    return _GENERATORS[topic]()


# ======================================================================
# 7. Presets (GATE-classic transfer functions)
# ======================================================================

PRESETS = [
    ("Type 1, 3rd order (classic)  K/[s(s+1)(s+2)]", "K/(s*(s+1)*(s+2))", 2.0, 0.0,
     "Crosses the −ve real axis at −K/6 ⇒ stable for 0 < K < 6. Try K = 10 to see 2 clockwise encirclements."),
    ("Type 0, 3rd order  K/[(s+1)(s+2)(s+3)]", "K/((s+1)*(s+2)*(s+3))", 20.0, 0.0,
     "Starts at K/6, crosses at −K/60 ⇒ stable for 0 < K < 60."),
    ("Type 2 (always unstable)  K/[s²(s+1)]", "K/(s^2*(s+1))", 1.0, 0.0,
     "The double integrator gives a 360° infinite arc: Z = 2 for every K > 0."),
    ("Type 2 with zero  K(s+1)/[s²(s+10)]", "K*(s+1)/(s^2*(s+10))", 10.0, 0.0,
     "The zero adds lead so the plot stays above −1 ⇒ stable for all K > 0."),
    ("Open-loop unstable  K(s+1)/[s(s−1)]", "K*(s+1)/(s*(s-1))", 2.0, 0.0,
     "P = 1. Needs one CCW encirclement: stable for K > 1. Try K = 0.5."),
    ("Open-loop unstable  K(s+3)/[(s−1)(s+5)]", "K*(s+3)/((s-1)*(s+5))", 4.0, 0.0,
     "P = 1 and stable for K > 5/3: the CCW encirclement appears as K grows."),
    ("Conditionally stable (P = 1)  K/[(s−1)(s+2)(s+3)]", "K/((s-1)*(s+2)*(s+3))", 8.0, 0.0,
     "Stable only for 6 < K < 10 — both too little and too much gain are unstable."),
    ("Transport delay  K e^(−sT)/(s+1)", "K/(s+1)", 2.0, 1.0,
     "The delay adds −ωT phase: the plot spirals. Critical K ≈ 2.26 for T = 1."),
    ("Poles on the jω-axis  K/[(s²+4)(s+1)]", "K/((s^2+4)*(s+1))", 1.0, 0.0,
     "Indentations around ±j2 create infinite arcs at ω = 2 rad/s."),
    ("Non-minimum phase  K(2−s)/[s(s+1)]", "K*(2-s)/(s*(s+1))", 0.3, 0.0,
     "The RHP zero adds phase LAG. Crosses at −K ⇒ stable for 0 < K < 1."),
    ("Lead-compensated  K(s+2)/[s(s+1)(s+5)(s+10)]", "K*(s+2)/(s*(s+1)*(s+5)*(s+10))", 50.0, 0.0,
     "A zero improves the phase margin compared with the plain 4th-order system."),
    ("Biproper all-pass  K(1−s)/(1+s)", "K*(1-s)/(1+s)", 0.5, 0.0,
     "|L| = K at every ω — a circle of radius K from +K (ω = 0) to −K (ω = ∞)."),
]


# ======================================================================
# 8. Plotting helpers (matplotlib)
# ======================================================================
import tkinter as tk  # noqa: E402
from tkinter import ttk, messagebox  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("TkAgg")
import logging  # noqa: E402
import warnings  # noqa: E402
logging.getLogger("matplotlib").setLevel(logging.ERROR)
warnings.filterwarnings("ignore", message="Attempt to set non-positive")
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

BLUE, LBLUE, RED, GREEN = "#1f5fbf", "#86a9de", "#d62728", "#2a9d4b"
ORANGE, PURPLE, GRAY, INK = "#e07b00", "#7b3fbf", "#8a8a8a", "#1d3557"


def add_arrows(ax, z, color, n=2, size=15):
    z = np.asarray(z)
    z = z[np.isfinite(z)]
    if len(z) < 3:
        return
    d = np.abs(np.diff(z))
    cum = np.concatenate([[0.0], np.cumsum(d)])
    tot = cum[-1]
    if tot <= 1e-12:
        return
    for fr in np.linspace(0, 1, n + 2)[1:-1]:
        i = int(np.searchsorted(cum, fr * tot))
        i = min(max(i, 1), len(z) - 1)
        j = int(np.searchsorted(cum, max(fr * tot - 0.03 * tot, 0.0)))
        j = min(max(j, 0), i - 1)
        ax.annotate("", xy=(z[i].real, z[i].imag), xytext=(z[j].real, z[j].imag),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1.4,
                                    mutation_scale=size, shrinkA=0, shrinkB=0), zorder=5)


def plot_nyquist(ax, sysm, res, show_neg=True, show_arcs=True, compress_on=True,
                 arrows=True, lw=2.0, legend=True, title=None, small=False):
    ax.clear()
    R0 = res.R0
    C = (lambda z: compress(z, R0)) if compress_on else (lambda z: np.asarray(z))
    pts = [np.array([-1.0 + 0j, 0j])]
    labelled = set()

    def lab(key, text):
        if key in labelled:
            return None
        labelled.add(key)
        return text

    for pc in res.contour:
        k = pc["kind"]
        z = C(pc["L"])
        z = z[np.isfinite(z)]
        if z.size == 0:
            continue
        if k == "pos":
            ax.plot(z.real, z.imag, color=BLUE, lw=lw, zorder=3, label=lab("pos", "ω : 0⁺ → +∞"))
            if arrows:
                add_arrows(ax, z, BLUE, 2, 12 if small else 15)
            pts.append(z)
        elif k == "neg":
            if not show_neg:
                continue
            ax.plot(z.real, z.imag, color=LBLUE, lw=lw * 0.8, ls="--", zorder=2, label=lab("neg", "ω : −∞ → 0⁻ (mirror)"))
            if arrows:
                add_arrows(ax, z, LBLUE, 2, 12 if small else 15)
            pts.append(z)
        elif k in ("indent", "indent0"):
            if not show_arcs:
                continue
            ax.plot(z.real, z.imag, color=RED, lw=lw * 0.8, ls=":", zorder=2,
                    label=lab("arc", "∞-radius arc (indentation at jω-axis pole)"))
            if arrows:
                add_arrows(ax, z, RED, 1, 12 if small else 15)
            pts.append(z)
        elif show_neg:
            ax.plot(z.real, z.imag, color=GRAY, lw=1, ls=":", zorder=1)

    ax.axhline(0, color="0.55", lw=0.8, zorder=1)
    ax.axvline(0, color="0.55", lw=0.8, zorder=1)
    ax.plot([-1], [0], marker="X", color=RED, ms=9 if small else 11, mec="white", mew=1, zorder=6,
            label=lab("crit", "critical point −1 + j0"))
    if not small:
        ax.annotate("−1 + j0", (-1, 0), xytext=(-8, 10), textcoords="offset points", color=RED,
                    ha="right", fontsize=10, fontweight="bold")
    allz = np.concatenate(pts)
    allz = allz[np.isfinite(allz)]
    if compress_on and (res.has_far or (allz.size and np.max(np.abs(allz)) > R0 * 1.001)):
        ax.add_artist(Circle((0, 0), R0, fill=False, ls=(0, (2, 3)), color="0.6", lw=0.9, zorder=1))
        ax.add_artist(Circle((0, 0), 2 * R0, fill=False, ls=":", color="0.75", lw=0.9, zorder=1))
        if not small:
            ax.text(R0 * 0.72, R0 * 0.72, f" true scale inside |L| = {fmt(R0)}", color="0.4", fontsize=8,
                    ha="left", va="bottom")
            ax.text(-1.42 * R0, -1.42 * R0, "|L| → ∞ (outer circle) ", color="0.5", fontsize=8, ha="right", va="top")
    ax.margins(0.07)
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(True, alpha=0.25)
    fs = 8 if small else 10
    ax.tick_params(labelsize=fs - 1)
    if not small:
        ax.set_xlabel("Re L(jω)", fontsize=fs)
        ax.set_ylabel("Im L(jω)", fontsize=fs)
    if title:
        ax.set_title(title, fontsize=fs + 1)
    if legend:
        ax.legend(loc="best", fontsize=8, framealpha=0.85)


def make_text(parent, font=("Consolas", 10), bg="#fbfbfd", **kw):
    fr = ttk.Frame(parent)
    t = tk.Text(fr, wrap="word", font=font, relief="flat", bg=bg, padx=10, pady=8,
                highlightthickness=0, **kw)
    sb = ttk.Scrollbar(fr, orient="vertical", command=t.yview)
    t.configure(yscrollcommand=sb.set)
    sb.pack(side="right", fill="y")
    t.pack(side="left", fill="both", expand=True)
    fam, size = font[0], font[1]
    t.tag_configure("h", font=(fam, size + 1, "bold"), foreground=INK, spacing1=8, spacing3=2)
    t.tag_configure("h1", font=("Segoe UI", size + 5, "bold"), foreground=INK, spacing1=10, spacing3=4)
    t.tag_configure("h2", font=("Segoe UI", size + 2, "bold"), foreground=BLUE, spacing1=10, spacing3=2)
    t.tag_configure("key", foreground=BLUE, font=(fam, size, "bold"))
    t.tag_configure("good", foreground=GREEN, font=(fam, size, "bold"))
    t.tag_configure("bad", foreground=RED, font=(fam, size, "bold"))
    t.tag_configure("warn", foreground=ORANGE)
    t.tag_configure("note", foreground="#555555", font=(fam, size, "italic"))
    t.tag_configure("body", lmargin1=0, lmargin2=28)
    t.configure(state="disabled")
    return fr, t


def set_text(t, segments):
    t.configure(state="normal")
    t.delete("1.0", "end")
    for s, tag in segments:
        t.insert("end", s, (tag, "body") if tag else ("body",))
    t.configure(state="disabled")


def small_canvas(canvas):
    """Let the figure follow the pane size instead of forcing its own size."""
    canvas.get_tk_widget().configure(width=320, height=240)
    return canvas


def analysis_report(sysm, res, K, linearK, note=None):
    out = []

    def H(t):
        out.append((t + "\n", "h"))

    def P(t, tag=""):
        out.append((t + "\n", tag))

    if note:
        P("💡 " + note, "note")
    H("STEP 1 · Open-loop transfer function")
    P(f"  L(s) = {sysm.expr_str()}")
    P(f"  Open-loop poles : {roots_str(sysm.poles)}")
    P(f"  Open-loop zeros : {roots_str(sysm.zeros)}")
    P(f"  Type = {sysm.type}  ·  n = {sysm.n} poles, m = {sysm.m} zeros  ·  n − m = {sysm.rel}")
    if sysm.cancelled:
        P(f"  ⚠ Pole-zero cancellation at s = {roots_str(np.array(sysm.cancelled))}. "
          "A cancelled RHP pole is a hidden unstable mode!", "warn")
    H("STEP 2 · P = open-loop poles in the RHP")
    P(f"  P = {sysm.P}" + (f"     (at s = {roots_str(np.array(sysm.rhp_poles))})" if sysm.P else ""), "key")
    if sysm.n0p or sysm.axis_w:
        P("  Poles ON the jω-axis are bypassed by tiny semicircles to the RIGHT,")
        P("  so they are NOT counted in P. Each creates an infinite-radius arc:")
        if sysm.n0p:
            P(f"   • {sysm.n0p} pole(s) at s = 0 → ∞-arc sweeping {180 * sysm.n0p}° clockwise (ω: 0⁻ → 0⁺)")
        for w in sysm.axis_w:
            P(f"   • pole(s) at s = ±j{fmt(w)} → ∞-arc(s) of {180 * sysm.axis_order[w]}° clockwise at ω = ±{fmt(w)}")
    H("STEP 3 · Key points of the polar plot (ω: 0⁺ → ∞)")
    start, end, _, _ = sysm.endpoints()
    P(f"  ω → 0⁺ : {start}")
    if res.asym is not None:
        P(f"           low-frequency asymptote: Re L → {fmt(res.asym)}")
    P(f"  ω → ∞  : {end}")
    if res.real_x:
        P("  Real-axis crossings (Im L = 0):")
        for c in res.real_x[:6]:
            P(f"     ω = {fmt(c['w'])} rad/s  →  L = {fmt(c['L'].real)}")
        if len(res.real_x) > 6:
            P(f"     … and {len(res.real_x) - 6} more (spiral)")
    else:
        P("  Real-axis crossings: none for ω > 0")
    if res.imag_x:
        P("  Imaginary-axis crossings (Re L = 0):")
        for c in res.imag_x[:4]:
            P(f"     ω = {fmt(c['w'])} rad/s  →  L = j({fmt(c['L'].imag)})")
    P("  The ω < 0 half is the mirror image about the real axis.", "note")
    H("STEP 4 · Encirclements of −1 + j0")
    if res.marginal:
        P("  The plot passes THROUGH −1 + j0 → N is undefined.", "bad")
    else:
        dirn = "clockwise" if res.N > 0 else "counter-clockwise"
        P(f"  N = {res.N:+d}   " + (f"({abs(res.N)} net {dirn})" if res.N else "(no net encirclement)"), "key")
        P("  Convention: clockwise = +1, counter-clockwise = −1.", "note")
    H("STEP 5 · Nyquist criterion  Z = P + N")
    if res.marginal:
        P("  MARGINALLY STABLE: closed-loop poles on the jω-axis (sustained oscillation).", "bad")
    else:
        P(f"  Z = {sysm.P} + ({res.N}) = {res.Z}", "key")
        if res.Z == 0:
            P("  ⇒ Closed loop is STABLE ✔", "good")
        else:
            P(f"  ⇒ Closed loop is UNSTABLE ✘  ({res.Z} closed-loop pole(s) in the RHP)", "bad")
    if res.char is not None:
        P(f"  Check: 1 + G(s)H(s) = 0  ⇒  {poly_str(res.char)} = 0")
        P(f"         closed-loop poles: {roots_str(res.cl_poles)}")
        agree = res.marginal or res.Z_poly == res.Z
        P(f"         RHP roots = {res.Z_poly}   {'✔ agrees with Nyquist' if agree else '✘ differs'}",
          "good" if agree else "bad")
    else:
        P("  (With a delay there are infinitely many closed-loop poles — Routh cannot be used,", "note")
        P("   but Nyquist still works. That's why GATE loves delay questions!)", "note")
    H("STEP 6 · Relative stability")
    if res.gm:
        P(f"  Phase crossover ω_pc = {fmt(res.gm['w'])} rad/s,  L(jω_pc) = {fmt(res.gm['L'].real)}")
        P(f"  Gain margin GM = 1/{fmt(abs(res.gm['L'].real))} = {fmt(res.gm['gm'])}  =  {fmt(res.gm['gm_db'])} dB", "key")
        if linearK:
            P(f"  ⇒ the plot hits −1 if the gain is multiplied by {fmt(res.gm['gm'])}  (K → {fmt(K * res.gm['gm'])})")
    else:
        P("  No phase crossover (plot never cuts the −ve real axis) ⇒ GM = ∞", "key")
    if res.pm:
        P(f"  Gain crossover ω_gc = {fmt(res.pm['w'])} rad/s  (|L| = 1)")
        P(f"  Phase margin PM = 180° + ∠L(jω_gc) = {fmt(res.pm['pm'])}°", "key")
    else:
        P("  |L(jω)| never equals 1 ⇒ PM undefined (∞)", "key")
    if not sysm.min_phase:
        P("  ⚠ Open-loop unstable / non-minimum-phase / delay: decide stability with Z = P + N, "
          "NOT from the signs of GM and PM.", "warn")
    else:
        P("  (Minimum phase & open-loop stable: GM > 0 dB and PM > 0° ⇔ stable.)", "note")
    return out


def num_from(text):
    text = (text or "").strip()
    try:
        return float(text)
    except ValueError:
        tf, _ = parse_tf(text, 1.0)
        if len(tf.num) == 1 and len(tf.den) == 1:
            return float(tf.num[0] / tf.den[0])
        raise ValueError(f"'{text}' is not a number")


# ======================================================================
# 9. Tabs
# ======================================================================


class NyquistTab(ttk.Frame):
    def __init__(self, nb, app):
        super().__init__(nb)
        self.app = app
        self.anim_job = None
        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw)
        right = ttk.Frame(pw)
        pw.add(left, weight=3)
        pw.add(right, weight=1)

        self.fig = Figure(figsize=(9, 6.2), dpi=96, layout="constrained")
        gs = self.fig.add_gridspec(2, 2, width_ratios=[1.8, 1])
        self.ax = self.fig.add_subplot(gs[:, 0])
        self.axm = self.fig.add_subplot(gs[0, 1])
        self.axp = self.fig.add_subplot(gs[1, 1], sharex=self.axm)
        self.canvas = small_canvas(FigureCanvasTkAgg(self.fig, master=left))

        ctr = ttk.Frame(left, padding=(4, 2))
        ctr.pack(side="bottom", fill="x")
        self.v_neg = tk.BooleanVar(value=True)
        self.v_arcs = tk.BooleanVar(value=True)
        self.v_comp = tk.BooleanVar(value=True)
        self.v_vec = tk.BooleanVar(value=True)
        for txt, var in (("−ω mirror half", self.v_neg), ("∞ arcs", self.v_arcs),
                         ("log-compress far field", self.v_comp), ("show L and 1+L vectors", self.v_vec)):
            ttk.Checkbutton(ctr, text=txt, variable=var, command=self.redraw).pack(side="left", padx=4)
        self.anim_btn = ttk.Button(ctr, text="▶ Animate ω", command=self.toggle_anim, width=12)
        self.anim_btn.pack(side="right", padx=3)
        ttk.Button(ctr, text="Full view", command=self.redraw).pack(side="right", padx=3)
        ttk.Button(ctr, text="Zoom near −1", command=self.zoom_crit).pack(side="right", padx=3)

        sl = ttk.Frame(left, padding=(4, 0))
        sl.pack(side="bottom", fill="x")
        ttk.Label(sl, text="ω cursor:", font=("Segoe UI", 10, "bold")).pack(side="left")
        self.w_scale = ttk.Scale(sl, from_=0, to=1000, orient="horizontal", command=lambda v: self.update_cursor())
        self.w_scale.set(450)
        self.w_scale.pack(side="left", fill="x", expand=True, padx=6)
        self.readout = tk.StringVar()
        ttk.Label(left, textvariable=self.readout, font=("Consolas", 10), foreground=PURPLE,
                  padding=(6, 0)).pack(side="bottom", fill="x")
        tb = NavigationToolbar2Tk(self.canvas, left, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)

        fr, self.info = make_text(right, font=("Consolas", 10), width=50)
        fr.pack(fill="both", expand=True)

    # ------------------------------------------------------------
    def refresh(self):
        a = self.app
        if a.sys is None:
            return
        set_text(self.info, analysis_report(a.sys, a.res, a.K, a.linearK, a.preset_note))
        self.redraw()

    def _w_of_slider(self):
        bd = self.app.bd
        lo, hi = math.log10(bd.w[0]), math.log10(bd.w[-1])
        return 10 ** (lo + (hi - lo) * float(self.w_scale.get()) / 1000.0)

    def redraw(self):
        a = self.app
        if a.sys is None:
            return
        plot_nyquist(self.ax, a.sys, a.res, self.v_neg.get(), self.v_arcs.get(), self.v_comp.get(),
                     title="Nyquist plot of L(s) = G(s)H(s)")
        verdict = ("MARGINAL" if a.res.marginal else "STABLE" if a.res.Z == 0 else "UNSTABLE")
        col = ORANGE if a.res.marginal else GREEN if a.res.Z == 0 else RED
        self.ax.text(0.02, 0.98, f"P = {a.res.P}   N = {a.res.N:+d}   Z = P + N = {a.res.Z}\n{verdict}",
                     transform=self.ax.transAxes, va="top", ha="left", fontsize=11, fontweight="bold",
                     color=col, bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=col, alpha=0.9), zorder=10)
        bd = a.bd
        self.axm.clear()
        self.axp.clear()
        self.axm.semilogx(bd.w, bd.mag, color=BLUE, lw=1.6)
        self.axm.axhline(0, color="0.5", lw=0.8)
        self.axp.semilogx(bd.w, bd.phase, color=BLUE, lw=1.6)
        lo, hi = np.nanmin(bd.phase), np.nanmax(bd.phase)
        for k in range(-4, 3):
            ref = -180 + 360 * k
            if lo - 30 <= ref <= hi + 30:
                self.axp.axhline(ref, color=RED, lw=0.8, ls="--")
        m_lo, m_hi = np.nanpercentile(bd.mag, [1, 99])
        self.axm.set_ylim(max(m_lo, -120) - 5, min(m_hi, 120) + 5)
        if a.res.pm:
            self.axm.plot([a.res.pm["w"]], [0], "o", color=GREEN, ms=5)
        if a.res.gm:
            self.axp.plot([a.res.gm["w"]], [-180 + 360 * round((np.interp(math.log10(a.res.gm["w"]), np.log10(bd.w), bd.phase) + 180) / 360)],
                          "o", color=RED, ms=5)
        self.axm.set_title("|L(jω)|  (dB)", fontsize=9)
        self.axp.set_title("∠L(jω)  (deg)", fontsize=9)
        self.axp.set_xlabel("ω (rad/s)", fontsize=9)
        for ax in (self.axm, self.axp):
            ax.grid(True, which="both", alpha=0.25)
            ax.tick_params(labelsize=8)
        # cursor artists
        self.c_pt, = self.ax.plot([], [], "o", color=PURPLE, ms=9, zorder=8)
        self.c_vec, = self.ax.plot([], [], "-", color=PURPLE, lw=1.6, zorder=7)
        self.c_vec1, = self.ax.plot([], [], "--", color=GREEN, lw=1.6, zorder=7)
        self.c_m = self.axm.axvline(1, color=PURPLE, lw=1.2)
        self.c_p = self.axp.axvline(1, color=PURPLE, lw=1.2)
        self.c_mp, = self.axm.plot([], [], "o", color=PURPLE, ms=6)
        self.c_pp, = self.axp.plot([], [], "o", color=PURPLE, ms=6)
        self.update_cursor(draw=False)
        self.canvas.draw_idle()

    def update_cursor(self, draw=True):
        a = self.app
        if a.sys is None or not hasattr(self, "c_pt"):
            return
        w = self._w_of_slider()
        L = complex(a.sys.L(1j * w))
        z = compress(L, a.res.R0) if self.v_comp.get() else L
        self.c_pt.set_data([z.real], [z.imag])
        if self.v_vec.get():
            self.c_vec.set_data([0, z.real], [0, z.imag])
            self.c_vec1.set_data([-1, z.real], [0, z.imag])
        else:
            self.c_vec.set_data([], [])
            self.c_vec1.set_data([], [])
        lw = np.log10(a.bd.w)
        mag = 20 * math.log10(max(abs(L), 1e-300))
        ph = float(np.interp(math.log10(w), lw, a.bd.phase))
        self.c_m.set_xdata([w, w])
        self.c_p.set_xdata([w, w])
        self.c_mp.set_data([w], [mag])
        self.c_pp.set_data([w], [ph])
        sgn = "+" if L.imag >= 0 else "−"
        self.readout.set(f"ω = {fmt(w)} rad/s   L(jω) = {fmt(L.real)} {sgn} j{fmt(abs(L.imag))}   "
                         f"|L| = {fmt(abs(L))} ({fmt(mag)} dB)   ∠L = {fmt(ph)}°   |1+L| = {fmt(abs(1 + L))}"
                         "   [purple = L, green dashed = 1 + L]")
        if draw:
            self.canvas.draw_idle()

    def zoom_crit(self):
        self.ax.set_xlim(-2.6, 1.2)
        self.ax.set_ylim(-2.0, 2.0)
        self.canvas.draw_idle()

    def toggle_anim(self):
        if self.anim_job:
            self.after_cancel(self.anim_job)
            self.anim_job = None
            self.anim_btn.configure(text="▶ Animate ω")
            return
        self.anim_btn.configure(text="■ Stop")
        self.w_scale.set(0)
        self._anim_step()

    def _anim_step(self):
        v = float(self.w_scale.get()) + 4
        if v > 1000:
            v = 0
        self.w_scale.set(v)
        self.update_cursor()
        self.anim_job = self.after(30, self._anim_step)


class BodeTab(ttk.Frame):
    def __init__(self, nb, app):
        super().__init__(nb)
        self.app = app
        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw)
        right = ttk.Frame(pw)
        pw.add(left, weight=3)
        pw.add(right, weight=1)
        self.fig = Figure(figsize=(9, 6.2), dpi=96, layout="constrained")
        self.axm = self.fig.add_subplot(211)
        self.axp = self.fig.add_subplot(212, sharex=self.axm)
        self.canvas = small_canvas(FigureCanvasTkAgg(self.fig, master=left))
        ctr = ttk.Frame(left, padding=(4, 2))
        ctr.pack(side="bottom", fill="x")
        self.v_asym = tk.BooleanVar(value=True)
        self.v_marg = tk.BooleanVar(value=True)
        self.v_corn = tk.BooleanVar(value=True)
        for txt, var in (("straight-line asymptotes", self.v_asym), ("gain & phase margins", self.v_marg),
                         ("corner frequencies", self.v_corn)):
            ttk.Checkbutton(ctr, text=txt, variable=var, command=self.refresh).pack(side="left", padx=4)
        tb = NavigationToolbar2Tk(self.canvas, left, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        fr, self.info = make_text(right, font=("Consolas", 10), width=48)
        fr.pack(fill="both", expand=True)

    def refresh(self):
        a = self.app
        if a.sys is None:
            return
        sysm, res, bd = a.sys, a.res, a.bd
        axm, axp = self.axm, self.axp
        axm.clear()
        axp.clear()
        axm.semilogx(bd.w, bd.mag, color=BLUE, lw=2, label="exact |L(jω)|")
        if self.v_asym.get():
            axm.semilogx(bd.w, bd.asym, color=ORANGE, lw=1.6, ls="--", label="asymptotic (straight-line)")
        axm.axhline(0, color="0.4", lw=0.9)
        both = np.concatenate([bd.mag, bd.asym]) if self.v_asym.get() else bd.mag
        lo, hi = np.nanpercentile(both, [1, 99])
        axm.set_ylim(max(lo, -140) - 8, min(hi, 140) + 8)
        axp.semilogx(bd.w, bd.phase, color=BLUE, lw=2, label="∠L(jω)")
        plo, phi = np.nanmin(bd.phase), np.nanmax(bd.phase)
        for k in range(-5, 3):
            ref = -180 + 360 * k
            if plo - 40 <= ref <= phi + 40:
                axp.axhline(ref, color=RED, lw=0.9, ls="--")
                axp.text(bd.w[0], ref, f" {ref}°", color=RED, fontsize=8, va="bottom")
        if self.v_corn.get():
            for c in bd.corners:
                for ax in (axm, axp):
                    ax.axvline(c["w"], color="0.7", lw=0.8, ls=":")
                axm.text(c["w"], 0.98, f" ω={fmt(c['w'], 3)}", fontsize=7, color="0.35", rotation=90,
                         ha="left", va="top", transform=axm.get_xaxis_transform())
        lw = np.log10(bd.w)
        if self.v_marg.get():
            if res.pm:
                wg = res.pm["w"]
                ph = float(np.interp(math.log10(wg), lw, bd.phase))
                ref = ph - res.pm["pm"]
                for ax in (axm, axp):
                    ax.axvline(wg, color=GREEN, lw=1, ls="-.")
                axp.annotate("", xy=(wg, ph), xytext=(wg, ref),
                             arrowprops=dict(arrowstyle="<->", color=GREEN, lw=2))
                axp.text(wg * 1.12, (ph + ref) / 2, f"PM = {fmt(res.pm['pm'])}°", color=GREEN,
                         fontweight="bold", fontsize=10, va="center")
                axm.text(wg * 1.12, 2, f"ω_gc = {fmt(wg)}", color=GREEN, fontsize=9)
            if res.gm:
                wp = res.gm["w"]
                mg = 20 * math.log10(abs(res.gm["L"]))
                for ax in (axm, axp):
                    ax.axvline(wp, color=RED, lw=1, ls="-.")
                axm.annotate("", xy=(wp, mg), xytext=(wp, 0), arrowprops=dict(arrowstyle="<->", color=RED, lw=2))
                axm.text(wp * 1.12, mg / 2, f"GM = {fmt(res.gm['gm_db'])} dB", color=RED, fontweight="bold",
                         fontsize=10, va="center")
                axp.text(wp * 1.12, plo, f"ω_pc = {fmt(wp)}", color=RED, fontsize=9)
        axm.set_ylabel("Magnitude (dB)")
        axp.set_ylabel("Phase (deg)")
        axp.set_xlabel("ω (rad/s)  — log scale")
        axm.set_title(f"Bode plot of L(s) = {sysm.expr_str()}", fontsize=10)
        for ax in (axm, axp):
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(loc="lower left", fontsize=8)
        self.canvas.draw_idle()

        out = []
        H = lambda t: out.append((t + "\n", "h"))  # noqa: E731
        P = lambda t, tag="": out.append((t + "\n", tag))  # noqa: E731
        H("Asymptotic magnitude — how to draw it")
        P(f"  Bode gain K_dc = lim s^type·L(s) = {fmt(sysm.kdc)}  →  20·log|K_dc| = {fmt(20 * math.log10(abs(sysm.kdc)))} dB")
        P(f"  Initial slope = −20 × type = {-20 * sysm.type:+d} dB/dec")
        if sysm.type:
            P(f"  (the initial line, extended, passes through {fmt(20 * math.log10(abs(sysm.kdc)))} dB at ω = 1)")
        P(f"  Final slope = −20 × (n − m) = {-20 * sysm.rel:+d} dB/dec")
        H("Corner frequencies")
        if bd.corners:
            P("  ω (rad/s)   factor                 slope change")
            for c in bd.corners:
                extra = f"  (ζ = {fmt(c['zeta'], 3)})" if c["zeta"] is not None else ""
                P(f"  {fmt(c['w']):<10}  {c['kind']:<21}  {20 * c['order']:+d} dB/dec{extra}")
            if any(c["zeta"] is not None and c["zeta"] < 0.707 for c in bd.corners):
                P("  ζ < 0.707 → a resonant peak above the asymptote (exact ≠ straight line).", "note")
        else:
            P("  none (no finite non-zero poles or zeros)")
        H("Margins (read from the Bode plot)")
        if res.pm:
            P(f"  ω_gc = {fmt(res.pm['w'])} rad/s   (where |L| crosses 0 dB)")
            P(f"  PM = phase above −180° at ω_gc = {fmt(res.pm['pm'])}°", "key")
        else:
            P("  |L| never crosses 0 dB ⇒ PM = ∞", "key")
        if res.gm:
            P(f"  ω_pc = {fmt(res.gm['w'])} rad/s   (where phase crosses −180°)")
            P(f"  GM = 0 dB − |L(jω_pc)|dB = {fmt(res.gm['gm_db'])} dB", "key")
        else:
            P("  Phase never crosses −180° ⇒ GM = ∞", "key")
        if res.pm and res.gm:
            P(f"  ω_gc {'<' if res.pm['w'] < res.gm['w'] else '>'} ω_pc ⇒ "
              f"{'stable (for minimum phase)' if res.pm['w'] < res.gm['w'] else 'unstable (for minimum phase)'}",
              "good" if res.pm["w"] < res.gm["w"] else "bad")
        if sysm.T:
            P(f"  Delay e^(−{fmt(sysm.T)}s): magnitude unchanged, phase −ωT·57.3° — it eats PM!", "warn")
        H("Nyquist ↔ Bode dictionary")
        P("  |L| = 1 circle (Nyquist)     ↔  0 dB line (Bode)")
        P("  −ve real axis (Nyquist)      ↔  −180° line (Bode)")
        P("  distance −1 → crossing       ↔  GM in dB")
        P("  angle from −ve real axis     ↔  PM")
        P("  at |L| = 1")
        if not sysm.min_phase:
            P("\n  ⚠ Not minimum-phase / open-loop unstable: margins alone may mislead — use Nyquist.", "warn")
        set_text(self.info, out)


class KTab(ttk.Frame):
    def __init__(self, nb, app):
        super().__init__(nb)
        self.app = app
        top = ttk.Frame(self, padding=(6, 4))
        top.pack(fill="x")
        ttk.Label(top, text="Sweep K from").pack(side="left")
        self.kmin = tk.StringVar(value="0.001")
        self.kmax = tk.StringVar(value="10000")
        ttk.Entry(top, textvariable=self.kmin, width=8).pack(side="left", padx=4)
        ttk.Label(top, text="to").pack(side="left")
        ttk.Entry(top, textvariable=self.kmax, width=8).pack(side="left", padx=4)
        ttk.Button(top, text="Compute stable range of K", command=self.refresh).pack(side="left", padx=8)
        ttk.Label(top, text="(uses the expression above; K must appear in it, or it multiplies the whole G(s)H(s))",
                  foreground="#555").pack(side="left", padx=6)
        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw)
        right = ttk.Frame(pw)
        pw.add(left, weight=3)
        pw.add(right, weight=1)
        self.fig = Figure(figsize=(9, 6), dpi=96, layout="constrained")
        gs = self.fig.add_gridspec(2, 1, height_ratios=[1, 1.5])
        self.ax1 = self.fig.add_subplot(gs[0])
        self.ax2 = self.fig.add_subplot(gs[1])
        self.canvas = small_canvas(FigureCanvasTkAgg(self.fig, master=left))
        tb = NavigationToolbar2Tk(self.canvas, left, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        fr, self.info = make_text(right, width=46)
        fr.pack(fill="both", expand=True)

    def refresh(self):
        a = self.app
        if a.sys is None:
            return
        try:
            kmin, kmax = num_from(self.kmin.get()), num_from(self.kmax.get())
            if not (0 < kmin < kmax):
                raise ValueError("Need 0 < Kmin < Kmax")
        except Exception as e:  # noqa: BLE001
            set_text(self.info, [(f"⚠ {e}", "bad")])
            return
        ks = k_sweep(a.expr, a.T, kmin, kmax)
        self.ax1.clear()
        self.ax2.clear()
        out = []
        P = lambda t, tag="": out.append((t + "\n", tag))  # noqa: E731
        if not ks.ok:
            P(ks.msg, "bad")
            set_text(self.info, out)
            self.canvas.draw_idle()
            return
        Ks, Z = ks.Ks, ks.Z
        top = max(2, float(np.max(Z)) + 0.6)
        self.ax1.fill_between(Ks, 0, top, where=(Z == 0), color=GREEN, alpha=0.15, step="post",
                              label="stable (Z = 0)")
        self.ax1.semilogx(Ks, Z, drawstyle="steps-post", color=INK, lw=2, label="Z(K)")
        for c in ks.crit[:10]:
            self.ax1.axvline(c, color=RED, lw=1, ls=":")
            self.ax1.text(c, top * 0.92, f" {fmt(c)}", color=RED, fontsize=8, rotation=90, va="top")
        self.ax1.axvline(a.K, color=PURPLE, lw=1.6, ls="--", label=f"current K = {fmt(a.K)}")
        self.ax1.set_ylim(-0.2, top)
        self.ax1.set_xlim(Ks[0], Ks[-1])
        self.ax1.set_ylabel("Z = closed-loop\nRHP poles")
        self.ax1.set_xlabel("K (log scale)")
        self.ax1.set_title("Number of unstable closed-loop poles versus K   (0.5 = poles on the jω-axis)", fontsize=10)
        self.ax1.grid(True, which="both", alpha=0.25)
        self.ax1.legend(loc="upper left", fontsize=8)
        H = lambda t: out.append((t + "\n", "h"))  # noqa: E731
        H("Result")
        if ks.intervals:
            for iv in ks.intervals:
                P("  Closed loop stable for  " + interval_str(iv, kmin, kmax), "good")
        else:
            P(f"  Unstable for every K in [{fmt(kmin)}, {fmt(kmax)}]", "bad")
        if ks.crit:
            P("  Critical gains: " + ", ".join(fmt(c) for c in ks.crit[:8]) + (" …" if len(ks.crit) > 8 else ""))
        zc = Z[min(np.searchsorted(Ks, a.K), len(Z) - 1)]
        P(f"  Method: {ks.method}", "note")
        H("Why the −1/K trick works")
        P("  1 + K·L₁(s) = 0   ⟺   L₁(s) = −1/K")
        P("  Instead of stretching the plot by K, keep the K = 1 plot L₁(jω) fixed and slide the "
          "critical point −1/K along the negative real axis (purple ✕ below).")
        P("  Every negative-real-axis crossing x of L₁ gives a critical gain K = −1/x.")
        if ks.linear and ks.base_res is not None:
            br, bs = ks.base_res, ks.base
            plot_nyquist(self.ax2, bs, br, True, True, True, legend=False,
                         title="L₁(jω) (K = 1).   Closed loop: 1 + K·L₁ = 0  ⟺  L₁ = −1/K")
            px = compress(np.array([-1.0 / a.K + 0j]), br.R0)[0]
            self.ax2.plot([px.real], [0], marker="X", color=PURPLE, ms=13, mec="white", zorder=9)
            self.ax2.annotate(f"−1/K = {fmt(-1 / a.K)}", (px.real, 0), xytext=(0, -22), textcoords="offset points",
                              color=PURPLE, ha="center", fontweight="bold")
            for c in ks.crit[:8]:
                q = compress(np.array([-1.0 / c + 0j]), br.R0)[0]
                self.ax2.plot([q.real], [0], "o", color="black", ms=4, zorder=8)
            xs = [c["L"].real for c in br.real_x if c["L"].real < 0][:5]
            if xs:
                P("  Here L₁ crosses the −ve real axis at " + ", ".join(fmt(x) for x in xs) +
                  "  ⇒  K = " + ", ".join(fmt(-1 / x) for x in xs))
            P(f"  Current K = {fmt(a.K)} → −1/K = {fmt(-1 / a.K)}  →  Z = {fmt(zc)}",
              "good" if zc == 0 else "bad")
        else:
            self.ax2.text(0.5, 0.5, "K enters the expression non-linearly,\nso the −1/K picture does not apply.\n"
                          "(The Z(K) curve above is still exact.)", ha="center", va="center", transform=self.ax2.transAxes,
                          fontsize=11)
            self.ax2.set_axis_off()
        set_text(self.info, out)
        self.canvas.draw_idle()


class ArgTab(ttk.Frame):
    DEFAULT = "(s-1)*(s^2+4s+5)/((s+1)*(s-2)*(s^2+2s+10))"

    def __init__(self, nb, app):
        super().__init__(nb)
        self.app = app
        self.override = None
        self.anim_job = None
        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw, padding=6)
        right = ttk.Frame(pw)
        pw.add(left, weight=1)
        pw.add(right, weight=3)

        ttk.Label(left, text="F(s) =", font=("Segoe UI", 11, "bold")).pack(anchor="w")
        self.f_var = tk.StringVar(value=self.DEFAULT)
        e = ttk.Entry(left, textvariable=self.f_var, font=("Consolas", 11))
        e.pack(fill="x")
        e.bind("<Return>", lambda ev: self.compute())
        bf = ttk.Frame(left)
        bf.pack(fill="x", pady=4)
        ttk.Button(bf, text="Draw", command=self.compute).pack(side="left")
        ttk.Button(bf, text="Use 1 + G(s)H(s)", command=self.use_loop).pack(side="left", padx=4)
        ttk.Button(bf, text="Default", command=lambda: (self.f_var.set(self.DEFAULT), self.compute())).pack(side="left")
        self.shape = tk.StringVar(value="circle")
        sf = ttk.Frame(left)
        sf.pack(fill="x", pady=2)
        ttk.Label(sf, text="Contour:").pack(side="left")
        ttk.Radiobutton(sf, text="Circle", variable=self.shape, value="circle", command=self.compute).pack(side="left")
        ttk.Radiobutton(sf, text="Nyquist D (RHP)", variable=self.shape, value="D", command=self.compute).pack(side="left")
        self.cx = tk.Scale(left, from_=-6, to=6, resolution=0.1, orient="horizontal", label="centre σ (real)",
                           command=lambda v: self.compute())
        self.cy = tk.Scale(left, from_=-6, to=6, resolution=0.1, orient="horizontal", label="centre jω (imag)",
                           command=lambda v: self.compute())
        self.cr = tk.Scale(left, from_=0.2, to=15, resolution=0.1, orient="horizontal", label="radius",
                           command=lambda v: self.compute())
        self.cr.set(2.5)
        for w in (self.cx, self.cy, self.cr):
            w.pack(fill="x")
        self.v_comp = tk.BooleanVar(value=True)
        ttk.Checkbutton(left, text="log-compress large |F|", variable=self.v_comp, command=self.compute).pack(anchor="w")
        self.anim_btn = ttk.Button(left, text="▶ Animate the traversal", command=self.toggle_anim)
        self.anim_btn.pack(fill="x", pady=4)
        ttk.Label(left, text="Tip: click in the s-plane to move the circle.", foreground="#555").pack(anchor="w")
        fr, self.info = make_text(left, width=40, height=14)
        fr.pack(fill="both", expand=True, pady=(4, 0))

        self.fig = Figure(figsize=(9, 5.5), dpi=96, layout="constrained")
        self.ax_s = self.fig.add_subplot(121)
        self.ax_f = self.fig.add_subplot(122)
        self.canvas = small_canvas(FigureCanvasTkAgg(self.fig, master=right))
        self.tb = NavigationToolbar2Tk(self.canvas, right, pack_toolbar=False)
        self.tb.update()
        self.tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("button_press_event", self.on_click)
        self._ready = True
        self.compute()

    def use_loop(self):
        a = self.app
        if a.sys is None:
            return
        self.override = TF(np.polyadd(a.sys.tf.den, a.sys.tf.num), a.sys.tf.den)
        self.f_var.set(f"1 + G(s)H(s)   [from the main input, K = {fmt(a.K)}]")
        self.shape.set("D")
        self.cr.set(min(15, max(3, 2 * max([abs(p) for p in np.concatenate([a.sys.poles, a.sys.zeros, [1]])]))))
        self.compute()

    def on_click(self, ev):
        if ev.inaxes is self.ax_s and ev.button == 1 and self.tb.mode == "" and ev.xdata is not None:
            self.shape.set("circle")
            self.cx.set(round(ev.xdata, 1))
            self.cy.set(round(ev.ydata, 1))
            self.compute()

    def compute(self):
        if not getattr(self, "_ready", False):
            return
        txt = self.f_var.get()
        try:
            if self.override is not None and txt.startswith("1 + G(s)H(s)"):
                tf = self.override
            else:
                self.override = None
                tf, _ = parse_tf(txt, 1.0)
        except Exception as e:  # noqa: BLE001
            set_text(self.info, [(f"⚠ {e}", "bad")])
            return
        zeros = np.roots(tf.num) if len(tf.num) > 1 else np.zeros(0)
        poles = np.roots(tf.den) if len(tf.den) > 1 else np.zeros(0)
        shape = self.shape.get()
        c = complex(float(self.cx.get()), float(self.cy.get()))
        r = float(self.cr.get())
        s = contour_points(shape, c, r)
        with np.errstate(all="ignore"):
            F = np.polyval(tf.num, s) / np.polyval(tf.den, s)
            dang = np.angle(np.r_[F[1:], F[:1]] / F)
        N = int(round(-np.nansum(dang) / (2 * np.pi)))
        zin = inside(shape, c, r, zeros) if zeros.size else np.zeros(0, bool)
        pin = inside(shape, c, r, poles) if poles.size else np.zeros(0, bool)
        Zi, Pi = int(np.sum(zin)), int(np.sum(pin))
        on_contour = min([np.min(np.abs(s - q)) for q in np.concatenate([zeros, poles])] + [1e9]) < 0.02 * r
        self.data = SimpleNamespace(tf=tf, zeros=zeros, poles=poles, s=s, F=F, dang=dang, N=N, Zi=Zi, Pi=Pi,
                                    zin=zin, pin=pin, shape=shape, c=c, r=r)
        self.draw()
        out = []
        H = lambda t: out.append((t + "\n", "h"))  # noqa: E731
        P = lambda t, tag="": out.append((t + "\n", tag))  # noqa: E731
        H("Principle of argument")
        P("  Contour traversed CLOCKWISE.")
        P(f"  Zeros of F inside Γ : Z = {Zi}   {roots_str(zeros[zin]) if Zi else ''}", "key")
        P(f"  Poles of F inside Γ : P = {Pi}   {roots_str(poles[pin]) if Pi else ''}", "key")
        P(f"  Clockwise encirclements of the origin by F(Γ):  N = {N:+d}", "key")
        ok = (N == Zi - Pi)
        P(f"  Check  N = Z − P = {Zi} − {Pi} = {Zi - Pi}   {'✔' if ok else '✘ (a root sits on the contour?)'}",
          "good" if ok else "bad")
        if on_contour:
            P("  ⚠ A pole/zero is (almost) ON the contour — move it a little.", "warn")
        H("Why?")
        P("  F(s) = k·Π(s − zᵢ)/Π(s − pⱼ)  ⇒  ∠F = Σ∠(s − zᵢ) − Σ∠(s − pⱼ).")
        P("  As s goes once round Γ, the vector (s − q) makes one full turn only if q is INSIDE Γ "
          "(press Animate and watch the thin lines). Inside zeros add one clockwise turn each, inside poles "
          "subtract one.")
        H("Link to Nyquist")
        P("  Take F(s) = 1 + G(s)H(s) and Γ = the D-contour enclosing the whole RHP:")
        P("  zeros of F = closed-loop poles (Z), poles of F = open-loop poles (P).")
        P("  Encircling 0 by 1 + GH  ≡  encircling −1 by GH  ⇒  N = Z − P, i.e. Z = P + N.")
        set_text(self.info, out)

    def draw(self):
        d = self.data
        axs, axf = self.ax_s, self.ax_f
        axs.clear()
        axf.clear()
        s = d.s
        sc = np.r_[s, s[:1]]
        axs.fill(s.real, s.imag, color=PURPLE, alpha=0.07)
        axs.plot(sc.real, sc.imag, color=PURPLE, lw=2)
        add_arrows(axs, sc, PURPLE, 3)
        for q, ins in zip(d.zeros, d.zin):
            axs.plot(q.real, q.imag, "o", ms=11 if ins else 8, mfc=GREEN if ins else "white", mec=GREEN, mew=2, zorder=5)
        for q, ins in zip(d.poles, d.pin):
            axs.plot(q.real, q.imag, "x", ms=12 if ins else 9, color=RED, mew=3 if ins else 1.8, zorder=5)
        axs.axhline(0, color="0.55", lw=0.8)
        axs.axvline(0, color="0.55", lw=0.8)
        allp = np.concatenate([s, d.zeros, d.poles, [0j]])
        x0, x1, y0, y1 = allp.real.min(), allp.real.max(), allp.imag.min(), allp.imag.max()
        pad = 0.1 * max(x1 - x0, y1 - y0, 1)
        axs.set_xlim(x0 - pad, x1 + pad)
        axs.set_ylim(y0 - pad, y1 + pad)
        axs.set_aspect("equal", adjustable="box")
        axs.grid(True, alpha=0.25)
        axs.set_title(f"s-plane: contour Γ (clockwise)\nzeros ○ inside: Z = {d.Zi}     poles ✕ inside: P = {d.Pi}", fontsize=10)
        axs.set_xlabel("σ")
        axs.set_ylabel("jω")

        Fa = np.abs(d.F[np.isfinite(d.F)])
        self.R0 = max(1.0, 2.0 * float(np.percentile(Fa, 60))) if Fa.size else 1.0
        zf = compress(d.F, self.R0) if self.v_comp.get() else d.F
        zfc = np.r_[zf, zf[:1]]
        good = np.isfinite(zfc)
        axf.plot(zfc.real[good], zfc.imag[good], color=ORANGE, lw=2)
        add_arrows(axf, zfc[good], ORANGE, 3)
        axf.plot([0], [0], "P", color="black", ms=12, zorder=6)
        axf.annotate("origin", (0, 0), xytext=(6, 6), textcoords="offset points", fontsize=9)
        axf.axhline(0, color="0.55", lw=0.8)
        axf.axvline(0, color="0.55", lw=0.8)
        axf.set_aspect("equal", adjustable="datalim")
        axf.grid(True, alpha=0.25)
        axf.set_title(f"F-plane: image F(Γ)\nN = {d.N:+d} clockwise encirclements of the origin (= Z − P)", fontsize=10)
        axf.set_xlabel("Re F")
        axf.set_ylabel("Im F")
        self.a_pt_s, = axs.plot([], [], "o", color="black", ms=8, zorder=8)
        self.a_pt_f, = axf.plot([], [], "o", color="black", ms=8, zorder=8)
        self.a_vec_f, = axf.plot([], [], "-", color="black", lw=1.5, zorder=7)
        self.a_trace, = axf.plot([], [], "-", color=BLUE, lw=3.5, alpha=0.6, zorder=6)
        self.a_lines = LineCollection([], linewidths=1, zorder=4)
        axs.add_collection(self.a_lines, autolim=False)
        self.a_txt = axf.text(0.02, 0.02, "", transform=axf.transAxes, fontsize=10, color=BLUE, fontweight="bold")
        self.zf = zf
        self.canvas.draw_idle()

    def toggle_anim(self):
        if self.anim_job:
            self.after_cancel(self.anim_job)
            self.anim_job = None
            self.anim_btn.configure(text="▶ Animate the traversal")
            return
        self.anim_btn.configure(text="■ Stop animation")
        self.anim_i = 0
        self._anim()

    def _anim(self):
        self._frame()
        self.anim_job = self.after(30, self._anim)

    def _frame(self):
        d = self.data
        n = len(d.s)
        i = self.anim_i % n
        s0 = d.s[i]
        self.a_pt_s.set_data([s0.real], [s0.imag])
        segs, cols = [], []
        for q in d.zeros:
            segs.append([(q.real, q.imag), (s0.real, s0.imag)])
            cols.append(GREEN)
        for q in d.poles:
            segs.append([(q.real, q.imag), (s0.real, s0.imag)])
            cols.append(RED)
        self.a_lines.set_segments(segs)
        self.a_lines.set_color(cols)
        zf = self.zf[i]
        if np.isfinite(zf):
            self.a_pt_f.set_data([zf.real], [zf.imag])
            self.a_vec_f.set_data([0, zf.real], [0, zf.imag])
        tr = self.zf[: i + 1]
        tr = tr[np.isfinite(tr)]
        self.a_trace.set_data(tr.real, tr.imag)
        acc = -np.degrees(np.nansum(d.dang[:i]))
        self.a_txt.set_text(f"clockwise turn of ∠F so far: {acc:.0f}°  (= {acc / 360:.2f} turns)")
        self.canvas.draw_idle()
        self.anim_i = (i + 8) % n


class QuizTab(ttk.Frame):
    def __init__(self, nb, app):
        super().__init__(nb)
        self.app = app
        self.q = None
        self.correct = 0
        self.total = 0
        self.streak = 0
        self.answered = False
        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw, padding=8)
        right = ttk.Frame(pw)
        pw.add(left, weight=2)
        pw.add(right, weight=3)

        row = ttk.Frame(left)
        row.pack(fill="x")
        ttk.Label(row, text="Topic:", font=("Segoe UI", 10, "bold")).pack(side="left")
        self.topic = tk.StringVar(value=QUIZ_TOPICS[0])
        ttk.Combobox(row, textvariable=self.topic, values=QUIZ_TOPICS, state="readonly", width=34).pack(side="left", padx=6)
        ttk.Button(row, text="New question ▶", command=self.new_question).pack(side="left")
        self.score = tk.StringVar(value="Score: 0 / 0")
        ttk.Label(left, textvariable=self.score, font=("Segoe UI", 11, "bold"), foreground=INK).pack(anchor="w", pady=(6, 2))
        self.qtext = tk.Text(left, wrap="word", font=("Segoe UI", 12), height=8, relief="flat", bg="#f5f7fb",
                             padx=10, pady=8, highlightthickness=0)
        self.qtext.pack(fill="x")
        self.choice = tk.IntVar(value=-1)
        self.rbs = []
        for i in range(4):
            rb = tk.Radiobutton(left, text="", variable=self.choice, value=i, font=("Segoe UI", 12), anchor="w",
                                justify="left", wraplength=560, padx=6, pady=2)
            rb.pack(fill="x", anchor="w")
            self.rbs.append(rb)
        self.rb_fg = self.rbs[0].cget("fg")
        bf = ttk.Frame(left)
        bf.pack(fill="x", pady=6)
        ttk.Button(bf, text="Submit answer", command=self.submit).pack(side="left")
        ttk.Button(bf, text="Show solution plot", command=self.show_solution).pack(side="left", padx=6)
        ttk.Button(bf, text="Open in analyzer", command=self.open_in_analyzer).pack(side="left")
        self.feedback = tk.StringVar()
        self.fb_label = ttk.Label(left, textvariable=self.feedback, font=("Segoe UI", 13, "bold"))
        self.fb_label.pack(anchor="w")
        fr, self.expl = make_text(left, font=("Consolas", 10), height=12)
        fr.pack(fill="both", expand=True, pady=(4, 0))

        self.fig = Figure(figsize=(7, 6), dpi=96, layout="constrained")
        self.canvas = small_canvas(FigureCanvasTkAgg(self.fig, master=right))
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.new_question()

    def refresh(self):
        pass

    def new_question(self):
        self.q = make_question(self.topic.get())
        self.answered = False
        self.choice.set(-1)
        self.qtext.configure(state="normal")
        self.qtext.delete("1.0", "end")
        self.qtext.insert("end", f"[{self.q.topic}]\n", ())
        self.qtext.insert("end", self.q.text)
        self.qtext.configure(state="disabled")
        letters = "abcd"
        for i, rb in enumerate(self.rbs):
            rb.configure(text=f"({letters[i]})  {self.q.options[i]}", fg=self.rb_fg, state="normal")
        self.feedback.set("")
        set_text(self.expl, [("Choose an option and press Submit.  Solve it on paper first — like the real exam!", "note")])
        self.draw_question()

    def draw_question(self, reveal=False):
        q = self.q
        self.fig.clear()
        if q.plot == "nyquist":
            ax = self.fig.add_subplot(111)
            expr, K, T = q.systems[0]
            sysm = LoopSystem.from_expr(expr, K, T)
            r = sysm.nyquist()
            plot_nyquist(ax, sysm, r, title="Complete Nyquist plot of G(s)H(s)")
            if reveal:
                ax.text(0.02, 0.98, f"P = {r.P},  N = {r.N:+d}  ⇒  Z = {r.Z}", transform=ax.transAxes, va="top",
                        fontsize=12, fontweight="bold", color=GREEN if r.Z == 0 else RED,
                        bbox=dict(fc="white", ec="0.6"))
        elif q.plot == "polar4":
            for i, (expr, K, T) in enumerate(q.systems):
                ax = self.fig.add_subplot(2, 2, i + 1)
                sysm = LoopSystem.from_expr(expr, K, T)
                r = sysm.nyquist()
                col = INK
                ttl = f"({'ABCD'[i]})"
                if reveal:
                    col = GREEN if i == q.answer else "0.5"
                    ttl += "  " + expr.replace("*", "·")
                plot_nyquist(ax, sysm, r, show_neg=False, show_arcs=False, legend=False, small=True)
                ax.set_title(ttl, fontsize=10, color=col, fontweight="bold")
        else:
            if reveal and q.systems:
                ax = self.fig.add_subplot(111)
                expr, K, T = q.systems[0]
                sysm = LoopSystem.from_expr(expr, K, T)
                r = sysm.nyquist()
                plot_nyquist(ax, sysm, r, title=f"Nyquist plot of  {expr.replace('*', '·')}")
                for c in r.phase_x[:2]:
                    ax.plot([compress(c['L'], r.R0).real], [0], "o", color=ORANGE, ms=8, zorder=9)
                    ax.annotate(f"crosses at {fmt(c['L'].real)}\nω_pc = {fmt(c['w'])}",
                                (compress(c['L'], r.R0).real, 0), xytext=(10, -30), textcoords="offset points",
                                color=ORANGE, fontsize=9, fontweight="bold")
            else:
                ax = self.fig.add_subplot(111)
                ax.set_axis_off()
                ax.text(0.5, 0.55, "✍", fontsize=60, ha="center", va="center", color="0.75")
                ax.text(0.5, 0.3, "Solve it on paper first.\nAfter submitting, press\n“Show solution plot”.",
                        fontsize=13, ha="center", va="center", color="0.4")
        self.canvas.draw_idle()

    def submit(self):
        if self.q is None or self.answered:
            return
        ch = self.choice.get()
        if ch < 0:
            self.feedback.set("Pick an option first.")
            return
        self.answered = True
        self.total += 1
        ok = ch == self.q.answer
        if ok:
            self.correct += 1
            self.streak += 1
            self.feedback.set("✔ Correct!")
            self.fb_label.configure(foreground=GREEN)
        else:
            self.streak = 0
            self.feedback.set(f"✘ Not quite — the answer is ({'abcd'[self.q.answer]}).")
            self.fb_label.configure(foreground=RED)
        for i, rb in enumerate(self.rbs):
            if i == self.q.answer:
                rb.configure(fg=GREEN)
            elif i == ch:
                rb.configure(fg=RED)
            rb.configure(state="disabled" if i not in (ch, self.q.answer) else "normal")
        pct = 100 * self.correct / self.total
        self.score.set(f"Score: {self.correct} / {self.total}  ({pct:.0f}%)   ·   streak {self.streak}")
        set_text(self.expl, [("Solution\n", "h"), (self.q.explanation, "")])
        self.draw_question(reveal=True)

    def show_solution(self):
        if self.q:
            self.draw_question(reveal=True)

    def open_in_analyzer(self):
        if self.q and self.q.load:
            expr, K, T = self.q.load
            self.app.set_inputs(expr, K, T, note=None)
            self.app.nb.select(0)


NOTES = r"""
# Frequency-response stability — GATE formula sheet
## 1. Why Nyquist?
• Closed-loop poles are the roots of 1 + G(s)H(s) = 0. Nyquist counts how many lie in the RHP using only the OPEN-loop frequency response L(jω) = G(jω)H(jω) — it works even with time delays, where Routh-Hurwitz fails.
• It also tells you HOW stable (gain margin, phase margin) — the distance of the plot from −1 + j0.
## 2. Principle of the argument   ▶ Tab ④
• Traverse a closed contour Γ clockwise in the s-plane. The image F(Γ) encircles the origin N = Z − P times clockwise, where Z and P are the zeros and poles of F(s) INSIDE Γ.
• Reason: ∠F = Σ∠(s − zᵢ) − Σ∠(s − pⱼ). Each vector (s − q) turns one full revolution only if q is inside Γ.
## 3. Nyquist criterion   ▶ Tab ①
• Take F(s) = 1 + L(s): zeros of F = closed-loop poles, poles of F = open-loop poles.
• Encirclement of the origin by 1 + L  ≡  encirclement of −1 + j0 by L.
•     Z = P + N         N = net CLOCKWISE encirclements of −1 + j0
• Stable  ⇔  Z = 0  ⇔  N = −P  (P counter-clockwise encirclements). Open-loop unstable systems CAN be closed-loop stable.
• Books differ (Nise: N = Z − P; some use counter-clockwise N and Z = P − N). Pick one convention and never mix.
## 4. The Nyquist contour
• Up the jω-axis from −j∞ to +j∞, then a semicircle of radius R → ∞ through the RHP — clockwise.
• Poles ON the jω-axis: go around them with a tiny semicircle (radius ε → 0) to the RIGHT, so they are not inside and NOT counted in P.
• A pole of order k at s = 0 maps to an arc of infinite radius sweeping k·180° CLOCKWISE from ω = 0⁻ to 0⁺. (Type 1 → 180°, Type 2 → 360°.)
• Strictly proper L(s): the big semicircle maps to the origin.
## 5. Sketching recipe (polar plot ω: 0⁺ → ∞)
• START (ω → 0⁺): Type 0 → finite point K_dc on the real axis; Type 1 → ∞ ∠−90°; Type 2 → ∞ ∠−180°; Type 3 → ∞ ∠−270°.
• END (ω → ∞): |L| → 0 entering along −90°·(n − m) (positive gain).
• Real-axis crossing: solve Im L(jω) = 0 → ω_pc, then evaluate L(jω_pc).
• Imaginary-axis crossing: solve Re L(jω) = 0.
• Type-1 asymptote: for K/[s(1 + sT₁)(1 + sT₂)] the plot approaches Re = −K(T₁ + T₂) as ω → 0⁺.
• Negative-ω half = mirror image about the real axis. Close with the ∞-arcs from section 4. Mark arrows!
## 6. Relative stability   ▶ Tabs ① ②
• Phase crossover ω_pc: ∠L = −180°.   GM = 1/|L(jω_pc)|,   GM(dB) = −20·log|L(jω_pc)|.
• Gain crossover ω_gc: |L| = 1.        PM = 180° + ∠L(jω_gc).
• Plot cuts the negative real axis at −a  ⇒  GM = 1/a and the critical gain is K_c = K/a.
• Minimum-phase, open-loop stable: stable ⇔ GM > 0 dB and PM > 0° (⇔ ω_gc < ω_pc).
• Open-loop unstable / non-minimum phase / delay: margins can mislead — always use Z = P + N.
• 2nd-order rule of thumb: ζ ≈ PM/100 (for PM < 60°).
## 7. Bode essentials   ▶ Tab ②
• Initial slope −20·(type) dB/dec; that line (extended) has value 20·log K_v at ω = 1.
• Real pole −20 dB/dec, real zero +20 dB/dec after its corner; complex pair ±40 dB/dec at ωₙ (resonant peak if ζ < 0.707).
• Straight-line error is 3 dB at a simple corner.
• Delay e^(−sT): magnitude 0 dB, phase −ωT rad = −57.3·ωT degrees.
• RHP zero: same magnitude as an LHP zero, but phase LAG (non-minimum phase).
## 8. Classic GATE results (memorise!)   ▶ Tab ③
• K/[s(s+a)(s+b)]:  ω_pc = √(ab), crossing at −K/[ab(a+b)], stable for 0 < K < ab(a+b).
• K/[(s+a)(s+b)(s+c)]:  ω_pc = √(ab+bc+ca), K_c = (a+b+c)(ab+bc+ca) − abc.
• K/[s(s+a)]:  GM = ∞,  PM = tan⁻¹(a/ω_gc).
• K/[s²(s+a)]:  unstable for every K > 0 (Z = 2).
• K(s+b)/[s²(s+a)]:  stable for all K > 0 if b < a, unstable if b > a.
• K·e^(−sT)/(s+1):  ω_pc from ωT + tan⁻¹ω = π;  K_c = √(1 + ω_pc²).
• K(s+1)/[s(s−1)]:  P = 1, stable for K > 1.
## 9. Classic traps
• Counting encirclements of the ORIGIN instead of −1 + j0.
• Forgetting the infinite arcs (Type ≥ 1) — they often decide N.
• Mixing clockwise / counter-clockwise conventions.
• Counting jω-axis poles in P.
• Judging open-loop unstable systems by GM/PM signs.
• Missing a pole-zero cancellation in the RHP (hidden instability).

# Study roadmap — your resources ↔ this app
## Day 1 · Purpose of Nyquist, the critical point
• Watch: NPTEL IIT Madras Week 10; Neso Academy "Nyquist Plot: Introduction".
• Do: Tab ① → preset "Type 0, 3rd order". Drag the ω cursor and watch the purple vector L(jω) and the green vector 1 + L(jω) (= distance from −1).
## Day 2 · Principle of argument
• Watch: "Nyquist Stability Criterion, Part 1". Read: Nise §10.3.
• Do: Tab ④. Move the circle so it swallows one zero, then one pole; press Animate and see N = Z − P. Then "Use 1 + G(s)H(s)".
## Day 3 · Sketching polar / Nyquist plots
• Watch: Neso "Sketching Nyquist Plots" + the YouTube plotting examples. Read: Nise §10.4, Ogata Ch. 7.
• Do: sketch on paper FIRST, then check in Tab ① (Step 3 lists start, end and crossings). Quiz: "Start / end" and "Identify the polar plot".
## Day 4 · Integrators and jω-axis poles
• Read: the alternate textbook's contour/indentation section; Nise §10.4 skill assessment.
• Do: presets Type 1, Type 2, "Poles on the jω-axis". Toggle "∞ arcs" off and see how N becomes wrong without them.
## Day 5 · Z = P + N and stability
• Watch: NPTEL IIT Delhi Lecture 35; Neso "Nyquist Stability Criterion"; Part 2 video. Read: Nise §10.5.
• Do: the open-loop unstable presets. Quiz: "Encirclements & Z = P + N" and "Stability from a Nyquist plot".
## Day 6 · Margins and range of K
• Do: Tab ② (margins on the Bode plot) and Tab ③ (the −1/K trick). Quiz: "crossing & gain margin", "Phase margin", "Range of K".
## Day 7 · PYQ marathon
• Solve: GATE Overflow + ExamSIDE Nyquist PYQs, then Tab ⑤ "All topics" — target 20 correct in a row.

# How to type transfer functions
• 10*(s+2)/(s*(s+1)*(s^2+4s+8))      ← * optional: 10(s+2)/(s(s+1)(s^2+4s+8))
• Use ^ or ** for powers, K for the gain (slider), the Delay box for e^(−sT).
• If K does not appear in the expression, the whole G(s)H(s) is multiplied by K.
• Non-unity feedback: type the product, e.g. (10/(s*(s+2)))*(1/(s+5)).
"""


class NotesTab(ttk.Frame):
    def __init__(self, nb, app):
        super().__init__(nb)
        fr, t = make_text(self, font=("Segoe UI", 11), bg="#ffffff")
        fr.pack(fill="both", expand=True)
        segs = []
        for line in NOTES.strip("\n").splitlines():
            if line.startswith("# "):
                segs.append((line[2:] + "\n", "h1"))
            elif line.startswith("## "):
                segs.append((line[3:] + "\n", "h2"))
            else:
                segs.append((line + "\n", ""))
        set_text(t, segs)

    def refresh(self):
        pass


# ======================================================================
# 10. Main window
# ======================================================================


class App(tk.Tk):
    TAB_NAMES = ["① Nyquist & Stability", "② Bode & Margins", "③ Stability vs K",
                 "④ Principle of Argument", "⑤ GATE Practice", "⑥ Notes & Roadmap"]

    def __init__(self):
        super().__init__()
        self.title("GATE Control Lab — Nyquist · Bode · Stability")
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        W, H = min(1560, int(sw * 0.95)), min(960, int(sh * 0.88))
        self.geometry(f"{W}x{H}+{max((sw - W) // 2, 0)}+{max((sh - H) // 4, 0)}")
        self.minsize(1000, 640)
        self._style()
        self.sys = self.res = self.bd = None
        self.K, self.T, self.expr, self.linearK = 1.0, 0.0, "", True
        self.preset_note = PRESETS[0][4]
        self._dirty = set()
        self._debounce = None
        self._busy_scale = False
        self.expr_var = tk.StringVar(value=PRESETS[0][1])
        self.k_var = tk.StringVar(value=f"{PRESETS[0][2]:g}")
        self.t_var = tk.StringVar(value=f"{PRESETS[0][3]:g}")
        self._build_top()
        self.status = tk.StringVar(value="Ready.")
        ttk.Label(self, textvariable=self.status, style="Status.TLabel", anchor="w").pack(fill="x", side="bottom")
        self.nb = ttk.Notebook(self)
        self.nb.pack(fill="both", expand=True, padx=6, pady=(0, 4))
        self.tabs = [NyquistTab(self.nb, self), BodeTab(self.nb, self), KTab(self.nb, self),
                     ArgTab(self.nb, self), QuizTab(self.nb, self), NotesTab(self.nb, self)]
        for t, n in zip(self.tabs, self.TAB_NAMES):
            self.nb.add(t, text=n)
        self.nb.bind("<<NotebookTabChanged>>", lambda e: self._refresh_current())
        self.preset_cb.current(0)
        self.analyze(quiet=True)

    def _style(self):
        st = ttk.Style(self)
        if sys.platform == "win32" and "vista" in st.theme_names():
            st.theme_use("vista")
        elif "clam" in st.theme_names():
            st.theme_use("clam")
        st.configure("Big.TLabel", font=("Segoe UI", 12, "bold"), foreground=INK)
        st.configure("Hint.TLabel", foreground="#555555", font=("Segoe UI", 9))
        st.configure("Status.TLabel", font=("Segoe UI", 10), padding=(8, 4))
        st.configure("Accent.TButton", font=("Segoe UI", 11, "bold"))
        st.configure("TNotebook.Tab", font=("Segoe UI", 11), padding=(12, 5))

    def _build_top(self):
        top = ttk.Frame(self, padding=(8, 6))
        top.pack(fill="x")
        r1 = ttk.Frame(top)
        r1.pack(fill="x")
        ttk.Label(r1, text="G(s)H(s) =", style="Big.TLabel").pack(side="left")
        e = ttk.Entry(r1, textvariable=self.expr_var, width=42, font=("Consolas", 13))
        e.pack(side="left", padx=(4, 12))
        e.bind("<Return>", lambda ev: self.analyze())
        ttk.Label(r1, text="K =", style="Big.TLabel").pack(side="left")
        ke = ttk.Entry(r1, textvariable=self.k_var, width=8, font=("Consolas", 13))
        ke.pack(side="left", padx=4)
        ke.bind("<Return>", lambda ev: self.analyze())
        self.k_scale = ttk.Scale(r1, from_=-2, to=3, orient="horizontal", length=200, command=self._k_slide)
        self.k_scale.pack(side="left", padx=(2, 12))
        ttk.Label(r1, text="Delay T =", style="Big.TLabel").pack(side="left")
        te = ttk.Entry(r1, textvariable=self.t_var, width=6, font=("Consolas", 13))
        te.pack(side="left", padx=4)
        te.bind("<Return>", lambda ev: self.analyze())
        ttk.Button(r1, text="Analyze ▶", style="Accent.TButton", command=self.analyze).pack(side="left", padx=10)
        r2 = ttk.Frame(top)
        r2.pack(fill="x", pady=(5, 0))
        ttk.Label(r2, text="GATE classics:", font=("Segoe UI", 10, "bold")).pack(side="left")
        self.preset_cb = ttk.Combobox(r2, values=[p[0] for p in PRESETS], state="readonly", width=50)
        self.preset_cb.pack(side="left", padx=6)
        self.preset_cb.bind("<<ComboboxSelected>>", lambda e: self.load_preset(self.preset_cb.current()))
        ttk.Label(r2, style="Hint.TLabel",
                  text="Syntax: 10(s+2)/(s(s+1)(s^2+4s+8))  ·  ^ = power  ·  K slider = gain (multiplies G(s)H(s) "
                       "if K is not in the expression)  ·  Delay box adds e^(−sT)").pack(side="left", padx=8)

    # ------------------------------------------------------------
    def load_preset(self, i):
        name, expr, K, T, note = PRESETS[i]
        self.set_inputs(expr, K, T, note)

    def set_inputs(self, expr, K, T, note=None):
        self.expr_var.set(expr)
        self.k_var.set(f"{K:g}")
        self.t_var.set(f"{T:g}")
        self.preset_note = note
        self.analyze()

    def _k_slide(self, v):
        if self._busy_scale:
            return
        K = 10 ** float(v)
        self.k_var.set(f"{K:.3g}")
        if self._debounce:
            self.after_cancel(self._debounce)
        self._debounce = self.after(160, lambda: self.analyze(quiet=True))

    def analyze(self, quiet=False):
        expr = self.expr_var.get()
        try:
            K = num_from(self.k_var.get())
            T = num_from(self.t_var.get() or "0")
            sysm = LoopSystem.from_expr(expr, K, T)
            res = sysm.nyquist()
            bd = sysm.bode()
        except Exception as e:  # noqa: BLE001
            self.status.set(f"⚠ {e}")
            if not quiet:
                messagebox.showerror("Cannot analyze", str(e), parent=self)
            return False
        self.sys, self.res, self.bd, self.K, self.T, self.expr = sysm, res, bd, K, T, expr
        self.linearK = _is_linear_in_K(expr, T)
        if K > 0 and -2 <= math.log10(K) <= 3:
            self._busy_scale = True
            self.k_scale.set(math.log10(K))
            self._busy_scale = False
        verdict = "MARGINAL" if res.marginal else ("STABLE ✔" if res.Z == 0 else f"UNSTABLE ✘ ({res.Z} RHP poles)")
        gm = f"{fmt(res.gm['gm_db'])} dB" if res.gm else "∞"
        pm = f"{fmt(res.pm['pm'])}°" if res.pm else "∞"
        self.status.set(f"L(s) = {sysm.expr_str()}     |     P = {res.P},  N = {res.N:+d},  Z = {res.Z}  →  {verdict}"
                        f"     |     GM = {gm},  PM = {pm}")
        self._dirty |= {0, 1, 2}
        self._refresh_current()
        return True

    def _refresh_current(self):
        try:
            idx = self.nb.index("current")
        except tk.TclError:
            return
        if idx in self._dirty:
            self._dirty.discard(idx)
            self.tabs[idx].refresh()


# ======================================================================
# 11. Self-test (renders every tab to PNG) and entry point
# ======================================================================


def run_selftest(outdir):
    import os
    import time
    os.makedirs(outdir, exist_ok=True)
    try:
        from PIL import ImageGrab
    except Exception:  # noqa: BLE001
        ImageGrab = None
    app = App()
    app.update()

    def grab(name):
        if ImageGrab is None:
            return
        app.lift()
        app.attributes("-topmost", True)
        app.update()
        time.sleep(0.6)
        app.update()
        x, y = app.winfo_rootx(), app.winfo_rooty()
        w, h = app.winfo_width(), app.winfo_height()
        ImageGrab.grab(bbox=(x, y, x + w, y + h), all_screens=True).save(os.path.join(outdir, name))

    log = []
    for i, p in enumerate(PRESETS):
        app.load_preset(i)
        for ti in (0, 1, 2):
            app.tabs[ti].refresh()
        app.update()
        app.tabs[0].fig.savefig(os.path.join(outdir, f"p{i:02d}_nyquist.png"), dpi=80)
        if i in (0, 4, 7):
            app.tabs[1].fig.savefig(os.path.join(outdir, f"p{i:02d}_bode.png"), dpi=80)
            app.tabs[2].fig.savefig(os.path.join(outdir, f"p{i:02d}_k.png"), dpi=80)
        r = app.res
        log.append(f"{p[0]:<55} P={r.P} N={r.N:+d} Z={r.Z} marg={r.marginal}")
    app.load_preset(0)
    for ti in range(6):
        app.nb.select(ti)
        app.update()
        grab(f"ui_tab{ti}.png")
    arg = app.tabs[3]
    app.nb.select(3)
    app.update()
    arg.anim_i = 0
    for _ in range(75):          # step the animation by hand (update() would never return while it runs)
        arg._frame()
    arg.canvas.draw()
    arg.fig.savefig(os.path.join(outdir, "arg.png"), dpi=80)
    arg.use_loop()
    arg.fig.savefig(os.path.join(outdir, "arg_loop.png"), dpi=80)
    quiz = app.tabs[4]
    app.nb.select(4)
    for k, topic in enumerate(QUIZ_TOPICS[1:]):
        quiz.topic.set(topic)
        quiz.new_question()
        app.update()
        quiz.fig.savefig(os.path.join(outdir, f"quiz{k}_q.png"), dpi=70)
        quiz.choice.set(quiz.q.answer)
        quiz.submit()
        app.update()
        quiz.fig.savefig(os.path.join(outdir, f"quiz{k}_sol.png"), dpi=70)
        log.append(f"quiz {topic}: ok")
    grab("ui_quiz_answered.png")
    nyq = app.tabs[0]
    app.nb.select(0)
    app.update()
    for v in (100, 400, 700, 950):
        nyq.w_scale.set(v)
        nyq.update_cursor(draw=False)
        nyq.canvas.draw()
    nyq.zoom_crit()
    nyq.canvas.draw()
    nyq.fig.savefig(os.path.join(outdir, "nyq_zoom.png"), dpi=80)
    app.destroy()
    print("\n".join(log))
    print("SELFTEST DONE")


def main():
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:  # noqa: BLE001
            pass
    if len(sys.argv) >= 2 and sys.argv[1] == "--selftest":
        run_selftest(sys.argv[2] if len(sys.argv) > 2 else "selftest_out")
        return
    App().mainloop()


if __name__ == "__main__":
    main()
