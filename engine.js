/* GATE Control Lab - math engine (no DOM). Port of gate_control_lab.py */
const GCL = (() => {
  'use strict';
  // ---------------- complex numbers ----------------
  const C = (re, im = 0) => ({ re, im });
  const cadd = (a, b) => C(a.re + b.re, a.im + b.im);
  const csub = (a, b) => C(a.re - b.re, a.im - b.im);
  const cmul = (a, b) => C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
  const cdiv = (a, b) => { const d = b.re * b.re + b.im * b.im; return C((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); };
  const cabs = a => Math.hypot(a.re, a.im);
  const carg = a => Math.atan2(a.im, a.re);
  const cexp = a => { const e = Math.exp(a.re); return C(e * Math.cos(a.im), e * Math.sin(a.im)); };
  const cscale = (a, k) => C(a.re * k, a.im * k);
  const cconj = a => C(a.re, -a.im);
  const cfin = a => Number.isFinite(a.re) && Number.isFinite(a.im);
  const angDiff = (a, b) => Math.atan2(a.re * b.im - a.im * b.re, a.re * b.re + a.im * b.im);
  const polyvalC = (p, s) => { let r = 0, i = 0; for (const c of p) { const nr = r * s.re - i * s.im + c; i = r * s.im + i * s.re; r = nr; } return C(r, i); };
  const logspace = (a, b, n) => { const o = []; for (let k = 0; k < n; k++) o.push(10 ** (a + (b - a) * k / (n - 1))); return o; };
  const linspace = (a, b, n) => { const o = []; for (let k = 0; k < n; k++) o.push(a + (b - a) * k / (n - 1)); return o; };
  const log10 = Math.log10;

  // ---------------- formatting ----------------
  function fmt(x, sig = 4) {
    x = Number(x);
    if (Number.isNaN(x)) return '—';
    if (!Number.isFinite(x)) return x > 0 ? '∞' : '−∞';
    if (Math.abs(x) < 1e-12) x = 0;
    const ax = Math.abs(x);
    let s;
    if (ax !== 0 && (ax < 1e-4 || ax >= 1e6)) {
      let [m, e] = x.toExponential(sig - 1).split('e');
      if (m.includes('.')) m = m.replace(/0+$/, '').replace(/\.$/, '');
      s = `${m}×10^${parseInt(e, 10)}`;
    } else s = String(Number(x.toPrecision(sig)));
    return s.replace(/-/g, '−');
  }
  const wrap180 = a => ((a + 180) % 360 + 360) % 360 - 180;
  function angStr(a) {
    a = -(((-a) % 360) + 360) % 360;
    if (Math.abs(a) < 1e-9) a = 0;
    const names = { '0': '+ve real axis', '-90': '−ve imaginary axis', '-180': '−ve real axis', '-270': '+ve imaginary axis' };
    const r = Math.round(a);
    let t = `${fmt(a)}°`;
    if (Math.abs(a - r) < 1e-6 && names[String(r)]) t += ` (${names[String(r)]})`;
    return t;
  }
  function rootsStr(r) {
    const out = [];
    [...r].sort((a, b) => a.re - b.re || a.im - b.im).forEach(z => {
      if (Math.abs(z.im) <= 1e-9 * Math.max(1, cabs(z))) out.push(fmt(z.re));
      else if (z.im > 0) out.push(`${fmt(z.re)} ± j${fmt(z.im)}`);
    });
    return out.length ? out.join(', ') : 'none';
  }

  // ---------------- polynomials ----------------
  function trim(c) {
    c = Array.from(c, Number);
    if (!c.length) return [0];
    const m = Math.max(...c.map(Math.abs));
    if (!m) return [0];
    let i = 0;
    while (Math.abs(c[i]) <= 1e-12 * m) i++;
    return c.slice(i);
  }
  function pmul(a, b) { const r = new Array(a.length + b.length - 1).fill(0); for (let i = 0; i < a.length; i++) for (let j = 0; j < b.length; j++) r[i + j] += a[i] * b[j]; return r; }
  function padd(a, b) { const n = Math.max(a.length, b.length); const r = new Array(n).fill(0); a.forEach((v, i) => { r[n - a.length + i] += v; }); b.forEach((v, i) => { r[n - b.length + i] += v; }); return r; }
  function polyStr(c, v = 's') {
    c = trim(c);
    const n = c.length - 1, terms = [];
    c.forEach((a, i) => {
      const p = n - i;
      if (Math.abs(a) < 1e-12) return;
      const sign = a < 0 ? '−' : '+', aa = Math.abs(a);
      let body;
      if (p === 0) body = fmt(aa);
      else body = (Math.abs(aa - 1) < 1e-12 ? '' : fmt(aa)) + (p === 1 ? v : `${v}^${p}`);
      terms.push([sign, body]);
    });
    if (!terms.length) return '0';
    let s = (terms[0][0] === '−' ? '−' : '') + terms[0][1];
    for (const [sg, b] of terms.slice(1)) s += ` ${sg} ${b}`;
    return s;
  }
  function roots(p) {
    p = trim(p);
    const out = [];
    const mx = Math.max(...p.map(Math.abs));
    while (p.length > 1 && Math.abs(p[p.length - 1]) <= 1e-14 * mx) { out.push(C(0, 0)); p = p.slice(0, -1); }
    const n = p.length - 1;
    if (n <= 0) return out;
    const a = p.map(x => x / p[0]);
    if (n === 1) { out.push(C(-a[1], 0)); return out; }
    if (n === 2) {
      const b = a[1], c = a[2], disc = b * b - 4 * c;
      if (disc >= 0) {
        const q = -(b + (b >= 0 ? 1 : -1) * Math.sqrt(disc)) / 2;
        out.push(C(q, 0), C(q !== 0 ? c / q : 0, 0));
      } else { const sq = Math.sqrt(-disc) / 2; out.push(C(-b / 2, sq), C(-b / 2, -sq)); }
      return out;
    }
    const da = a.slice(0, -1).map((v, i) => v * (n - i));
    const R = Math.pow(Math.abs(a[n]), 1 / n) || 1;
    let z = [];
    for (let k = 0; k < n; k++) { const th = 2 * Math.PI * k / n + 0.4; z.push(C(R * Math.cos(th), R * Math.sin(th))); }
    for (let it = 0; it < 1000; it++) {
      let mstep = 0;
      for (let k = 0; k < n; k++) {
        const pk = polyvalC(a, z[k]);
        if (pk.re === 0 && pk.im === 0) continue;
        const dk = polyvalC(da, z[k]);
        const ratio = cdiv(pk, dk);
        let sum = C(0, 0);
        for (let j = 0; j < n; j++) if (j !== k) sum = cadd(sum, cdiv(C(1, 0), csub(z[k], z[j])));
        const w = cdiv(ratio, csub(C(1, 0), cmul(ratio, sum)));
        if (!cfin(w)) continue;
        z[k] = csub(z[k], w);
        mstep = Math.max(mstep, cabs(w) / (1 + cabs(z[k])));
      }
      if (mstep < 1e-15) break;
    }
    // repeated roots converge only to ~1e-6: merge tight clusters to their mean
    const used = new Array(n).fill(false);
    for (let i = 0; i < n; i++) {
      if (used[i]) continue;
      const grp = [i];
      for (let j = i + 1; j < n; j++) if (!used[j] && cabs(csub(z[i], z[j])) <= 1e-4 * Math.max(1, cabs(z[i]))) grp.push(j);
      if (grp.length > 1) {
        const mean = cscale(grp.reduce((acc, k) => cadd(acc, z[k]), C(0, 0)), 1 / grp.length);
        grp.forEach(k => { z[k] = mean; used[k] = true; });
      }
    }
    z = z.map(r => (Math.abs(r.im) <= 1e-9 * Math.max(1, cabs(r)) ? C(r.re, 0) : r));
    return out.concat(z);
  }
  function polyFromRoots(rs) {
    let p = [C(1, 0)];
    for (const r of rs) {
      const q = new Array(p.length + 1).fill(null).map(() => C(0, 0));
      p.forEach((c, i) => { q[i] = cadd(q[i], c); q[i + 1] = csub(q[i + 1], cmul(c, r)); });
      p = q;
    }
    return p.map(c => c.re);
  }

  // ---------------- transfer functions + safe parser ----------------
  function TF(num, den = [1]) {
    num = trim(num); den = trim(den);
    if (den.length === 1 && den[0] === 0) throw new Error('Denominator is zero');
    const l = den[0];
    return { num: num.map(x => x / l), den: den.map(x => x / l), isTF: true };
  }
  const tfc = x => (x && x.isTF ? x : TF([x], [1]));
  const isZero = p => p.every(x => x === 0);
  const tfAdd = (a, b) => TF(padd(pmul(a.num, b.den), pmul(b.num, a.den)), pmul(a.den, b.den));
  const tfMul = (a, b) => TF(pmul(a.num, b.num), pmul(a.den, b.den));
  const tfDiv = (a, b) => { if (isZero(b.num)) throw new Error('Division by zero in expression'); return TF(pmul(a.num, b.den), pmul(a.den, b.num)); };
  function tfPow(a, n) {
    if (Math.abs(n) > 40) throw new Error('Power too large');
    let o = TF([1], [1]);
    for (let i = 0; i < Math.abs(n); i++) o = tfMul(o, a);
    return n >= 0 ? o : tfDiv(TF([1], [1]), o);
  }
  const both = (a, b) => typeof a === 'number' && typeof b === 'number';
  const vAdd = (a, b) => (both(a, b) ? a + b : tfAdd(tfc(a), tfc(b)));
  const vSub = (a, b) => (both(a, b) ? a - b : tfAdd(tfc(a), tfMul(tfc(b), tfc(-1))));
  const vMul = (a, b) => (both(a, b) ? a * b : tfMul(tfc(a), tfc(b)));
  const vDiv = (a, b) => { if (typeof b === 'number' && b === 0) throw new Error('Division by zero in expression'); return both(a, b) ? a / b : tfDiv(tfc(a), tfc(b)); };
  const vNeg = a => (typeof a === 'number' ? -a : tfMul(a, tfc(-1)));

  function tokenize(str) {
    str = String(str).replace(/\*\*/g, '^').replace(/[×·]/g, '*').replace(/[−–]/g, '-');
    const toks = [];
    let i = 0;
    while (i < str.length) {
      const ch = str[i];
      if (/\s/.test(ch)) { i++; continue; }
      if (/[0-9.]/.test(ch)) {
        const m = /^(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?/.exec(str.slice(i));
        if (!m) throw new Error(`Could not read a number near "${str.slice(i, i + 6)}"`);
        toks.push({ t: 'num', v: parseFloat(m[0]) }); i += m[0].length; continue;
      }
      if (/[A-Za-z_]/.test(ch)) {
        const id = /^[A-Za-z_][A-Za-z_0-9]*/.exec(str.slice(i))[0];
        i += id.length;
        if (['s', 'K', 'pi', 'sqrt', 'exp'].includes(id)) toks.push({ t: 'id', v: id });
        else if (/^[sK]+$/.test(id)) for (const c of id) toks.push({ t: 'id', v: c });
        else throw new Error(`Unknown symbol '${id}'. Use s for the Laplace variable and K for the gain.`);
        continue;
      }
      if ('+-*/^()'.includes(ch)) { toks.push({ t: ch }); i++; continue; }
      throw new Error(`Unexpected character '${ch}'`);
    }
    return toks;
  }
  function parseTF(str, K = 1) {
    if (!str || !String(str).trim()) throw new Error('Enter G(s)H(s), e.g.  K/(s*(s+1)*(s+2))');
    const toks = tokenize(str);
    let p = 0, usedK = false;
    const peek = () => toks[p];
    const next = () => toks[p++];
    const startsPrimary = t => t && (t.t === 'num' || t.t === 'id' || t.t === '(');
    function expr() { let v = term(); while (peek() && (peek().t === '+' || peek().t === '-')) { const op = next().t; const r = term(); v = op === '+' ? vAdd(v, r) : vSub(v, r); } return v; }
    function term() {
      let v = unary();
      for (;;) {
        const t = peek();
        if (t && (t.t === '*' || t.t === '/')) { next(); const r = unary(); v = t.t === '*' ? vMul(v, r) : vDiv(v, r); }
        else if (startsPrimary(t)) v = vMul(v, power());
        else break;
      }
      return v;
    }
    function unary() { const t = peek(); if (t && t.t === '-') { next(); return vNeg(unary()); } if (t && t.t === '+') { next(); return unary(); } return power(); }
    function power() {
      const b = primary();
      if (peek() && peek().t === '^') {
        next();
        const e = unary();
        if (e.isTF) throw new Error('Exponent must be a number');
        if (b.isTF) { if (Math.abs(e - Math.round(e)) > 1e-12) throw new Error('Powers of s must be integers'); return tfPow(b, Math.round(e)); }
        const v = Math.pow(b, e);
        if (!Number.isFinite(v)) throw new Error('Invalid constant power');
        return v;
      }
      return b;
    }
    function primary() {
      const t = next();
      if (!t) throw new Error('The expression ends too early');
      if (t.t === 'num') return t.v;
      if (t.t === '(') { const v = expr(); if (!peek() || peek().t !== ')') throw new Error('Missing )'); next(); return v; }
      if (t.t === 'id') {
        if (t.v === 's') return TF([1, 0], [1]);
        if (t.v === 'K') { usedK = true; return K; }
        if (t.v === 'pi') return Math.PI;
        if (t.v === 'exp') throw new Error('For a time delay e^(−sT) use the Delay T box instead of exp().');
        if (t.v === 'sqrt') {
          if (!peek() || peek().t !== '(') throw new Error('sqrt needs brackets: sqrt(2)');
          next(); const v = expr();
          if (!peek() || peek().t !== ')') throw new Error('Missing )'); next();
          if (v.isTF || v < 0) throw new Error('sqrt() only of a non-negative number');
          return Math.sqrt(v);
        }
      }
      throw new Error(`Unexpected '${t.t === 'id' ? t.v : t.t}'`);
    }
    const v = expr();
    if (p < toks.length) throw new Error(`Unexpected '${toks[p].t === 'id' ? toks[p].v : toks[p].t === 'num' ? toks[p].v : toks[p].t}'`);
    let tf = tfc(v);
    if (!usedK) tf = tfMul(tf, tfc(K));
    return { tf, usedK };
  }
  function cancelCommon(tf, tol = 1e-6) {
    if (tf.num.length < 2 || tf.den.length < 2) return { tf, cancelled: [] };
    const z = roots(tf.num), p = roots(tf.den), cancelled = [];
    for (let i = z.length - 1; i >= 0; i--) {
      const j = p.findIndex(q => cabs(csub(z[i], q)) <= tol * Math.max(1, cabs(q)));
      if (j >= 0) { cancelled.push(p[j]); p.splice(j, 1); z.splice(i, 1); }
    }
    if (!cancelled.length) return { tf, cancelled };
    const k = tf.num[0] / tf.den[0];
    return { tf: TF(polyFromRoots(z).map(x => x * k), polyFromRoots(p)), cancelled };
  }
  function bisect(f, a, b, it = 60) { let fa = f(a); for (let i = 0; i < it; i++) { const m = 0.5 * (a + b), fm = f(m); if (fa * fm <= 0) b = m; else { a = m; fa = fm; } } return 0.5 * (a + b); }
  const midW = (a, b) => (a > 0 && b / a > 1.01 ? Math.sqrt(a * b) : 0.5 * (a + b));
  const midLin = (a, b) => 0.5 * (a + b);

  // ---------------- loop system L(s) = G(s)H(s) e^(-sT) ----------------
  function makeSystem(tf0, T = 0) {
    const cc = cancelCommon(tf0);
    const tf = cc.tf;
    if (isZero(tf.num)) throw new Error('G(s)H(s) is identically zero.');
    if (tf.num.length > tf.den.length) throw new Error('G(s)H(s) must be proper: degree of numerator ≤ degree of denominator.');
    if (!(T >= 0)) throw new Error('Delay T must be ≥ 0.');
    const S = { tf, T, cancelled: cc.cancelled };
    S.zeros = tf.num.length > 1 ? roots(tf.num) : [];
    S.poles = tf.den.length > 1 ? roots(tf.den) : [];
    S.n = tf.den.length - 1; S.m = tf.num.length - 1; S.rel = S.n - S.m;
    S.khf = tf.num[0] / tf.den[0];
    const trailing = c => { const mx = Math.max(...c.map(Math.abs)); let k = 0; for (let i = c.length - 1; i >= 0; i--) { if (Math.abs(c[i]) <= 1e-14 * mx) k++; else break; } return k; };
    S.n0p = trailing(tf.den); S.n0z = trailing(tf.num);
    S.type = S.n0p - S.n0z;
    S.kdc = tf.num[tf.num.length - 1 - S.n0z] / tf.den[tf.den.length - 1 - S.n0p];
    const onAxis = q => Math.abs(q.re) <= 1e-6 * Math.max(1, cabs(q));
    S.axisPoles = S.poles.filter(onAxis);
    S.rhpPoles = S.poles.filter(q => q.re > 0 && !onAxis(q));
    S.rhpZeros = S.zeros.filter(q => q.re > 0 && !onAxis(q));
    S.P = S.rhpPoles.length;
    const ws = S.axisPoles.filter(q => q.im > 1e-9).map(q => q.im).sort((a, b) => a - b);
    S.axisW = [];
    for (const w of ws) if (!S.axisW.length || Math.abs(w - S.axisW[S.axisW.length - 1]) > 1e-6 * w) S.axisW.push(w);
    S.axisOrder = S.axisW.map(w => S.axisPoles.filter(q => Math.abs(q.im - w) <= 1e-6 * w).length);
    let feats = [...S.poles, ...S.zeros].map(cabs).filter(v => v > 1e-9);
    if (T > 0) feats.push(1 / T);
    if (!feats.length) feats = [1];
    S.fmin = Math.min(...feats); S.fmax = Math.max(...feats);
    S.wlo = S.fmin * 1e-3; S.whi = S.fmax * 1e3;
    const anchors = (S.n0p > 0 ? [0] : []).concat(S.axisW);
    const gaps = []; for (let i = 1; i < anchors.length; i++) gaps.push(anchors[i] - anchors[i - 1]);
    S.eps = 1e-3 * Math.min(S.fmin, ...gaps);
    S.minPhase = S.P === 0 && !S.rhpZeros.length && T === 0;
    S.L = s => { let v = cdiv(polyvalC(tf.num, s), polyvalC(tf.den, s)); if (T) v = cmul(v, cexp(cscale(s, -T))); return v; };
    S.exprStr = () => `(${polyStr(tf.num)}) / (${polyStr(tf.den)})` + (T ? ` · e^(−${fmt(T)}s)` : '');
    return S;
  }
  function fromExpr(expr, K = 1, T = 0) { return makeSystem(parseTF(expr, K).tf, T); }

  function refine(S, p, sOf, mid, maxPts = 24000) {
    let L;
    for (let pass = 0; pass < 14; pass++) {
      L = p.map(t => S.L(sOf(t)));
      const ins = [];
      for (let i = 0; i < p.length - 1; i++) {
        const a = L[i], b = L[i + 1];
        if (!cfin(a) || !cfin(b)) continue;
        const d1 = Math.abs(angDiff(C(1 + a.re, a.im), C(1 + b.re, b.im)));
        const big = Math.max(cabs(a), cabs(b));
        const d2 = big > 0.02 ? Math.abs(angDiff(a, b)) : 0;
        const rel = cabs(csub(b, a)) / (cabs(a) + cabs(b) + 0.3);
        if (d1 > 0.12 || d2 > 0.12 || rel > 0.02) ins.push(mid(p[i], p[i + 1]));
      }
      if (!ins.length || p.length >= maxPts) return { p, L };
      p = p.concat(ins).sort((x, y) => x - y);
    }
    L = p.map(t => S.L(sOf(t)));
    return { p, L };
  }
  function axisPiece(S, a, b, poleA, poleB) {
    if (b <= a) return { w: [a], L: [S.L(C(0, a))] };
    let base;
    if (a <= 0) { const wl = Math.min(S.wlo, b / 10); base = [0, ...logspace(log10(wl), log10(b), Math.floor(250 * log10(b / wl)) + 50)]; }
    else base = logspace(log10(a), log10(b), Math.floor(250 * log10(b / a)) + 50);
    for (let k = 0; k < 90; k++) {
      if (poleA != null) base.push(poleA + S.eps * 10 ** (3 * k / 89));
      if (poleB != null) base.push(poleB - S.eps * 10 ** (3 * k / 89));
    }
    let p = [...new Set(base)].filter(w => w >= a && w <= b).sort((x, y) => x - y);
    const r = refine(S, p, w => C(0, w), midW);
    return { w: r.p, L: r.L };
  }
  function indentPiece(S, center) {
    const r = refine(S, linspace(0, 1, 301), t => cadd(center, cscale(cexp(C(0, -Math.PI / 2 + Math.PI * t)), S.eps)), midLin);
    return { s: r.p.map(t => cadd(center, cscale(cexp(C(0, -Math.PI / 2 + Math.PI * t)), S.eps))), L: r.L };
  }
  function arcPiece(S, R) {
    const r = refine(S, linspace(0, 1, 301), t => cscale(cexp(C(0, Math.PI / 2 - Math.PI * t)), R), midLin, 8000);
    return { L: r.L };
  }
  function nyquist(S) {
    const eps = S.eps, R = S.whi;
    const pieces = [];
    let a = S.n0p > 0 ? eps : 0, prev = null;
    for (const wk of S.axisW) { pieces.push(['axis', a, wk - eps, prev, wk]); pieces.push(['indent', wk]); a = wk + eps; prev = wk; }
    pieces.push(['axis', a, R, prev, null]);
    const pos = [];
    for (const pc of pieces) {
      if (pc[0] === 'axis') { const r = axisPiece(S, pc[1], pc[2], pc[3], pc[4]); pos.push({ kind: 'pos', w: r.w, L: r.L }); }
      else { const r = indentPiece(S, C(0, pc[1])); pos.push({ kind: 'indent', w0: pc[1], L: r.L }); }
    }
    const origin = S.n0p > 0 ? { kind: 'indent0', L: indentPiece(S, C(0, 0)).L } : null;
    const arc = { kind: 'arc', L: arcPiece(S, R).L };
    const neg = [];
    for (const pc of [...pos].reverse()) {
      const d = { kind: pc.kind === 'pos' ? 'neg' : 'indent', L: pc.L.map(cconj).reverse() };
      if (pc.w) d.w = pc.w.map(w => -w).reverse();
      neg.push(d);
    }
    const contour = neg.concat(origin ? [origin] : [], pos, [arc]);
    const Lall = [].concat(...contour.map(c => c.L));
    let wind = 0, minD = Infinity;
    for (let i = 0; i < Lall.length; i++) {
      const a1 = Lall[i], b1 = Lall[(i + 1) % Lall.length];
      const Fa = C(1 + a1.re, a1.im), Fb = C(1 + b1.re, b1.im);
      if (cfin(Fa)) minD = Math.min(minD, cabs(Fa));
      if (cfin(Fa) && cfin(Fb)) wind += angDiff(Fa, Fb);
    }
    wind /= 2 * Math.PI;
    const N = Math.round(-wind);
    const res = { contour, Lclosed: Lall, N, Z: S.P + N, P: S.P, windRaw: -wind, marginal: minD < 1e-6, minDist: minD };
    crossings(S, res, pos.filter(p => p.kind === 'pos'));
    res.char = null;
    if (S.T === 0) {
      const ch = padd(S.tf.den, S.tf.num);
      const rts = trim(ch).length > 1 ? roots(ch) : [];
      const tol = z => 1e-7 * Math.max(1, cabs(z));
      res.char = ch; res.clPoles = rts;
      res.Zpoly = rts.filter(z => z.re > tol(z)).length;
      res.axisPoly = rts.filter(z => Math.abs(z.re) <= tol(z)).length;
      if (res.axisPoly) res.marginal = true;
    }
    res.asym = S.type === 1 ? S.L(C(0, S.wlo * 1e-4)).re : null;
    const cands = [1, ...res.realX.map(c => Math.abs(c.L.re))];
    if (S.type <= 0 && !S.axisW.length) {
      let mx = 0; for (const p of pos) if (p.kind === 'pos') for (const v of p.L) if (cfin(v)) mx = Math.max(mx, cabs(v));
      cands.push(mx);
    }
    res.R0 = Math.max(1.5, 1.25 * Math.max(...cands));
    res.hasFar = S.n0p > 0 || S.axisW.length > 0;
    return res;
  }
  function crossings(S, res, axisPieces) {
    const realX = [], imagX = [], gainX = [];
    const fRe = w => S.L(C(0, w)).im, fIm = w => S.L(C(0, w)).re, fG = w => cabs(S.L(C(0, w))) - 1;
    for (const pc of axisPieces) {
      const w = pc.w, L = pc.L;
      if (w.length < 2) continue;
      const cnt = { re: 0, im: 0, gc: 0 };
      for (let i = 0; i < w.length - 1; i++) {
        const a = L[i], b = L[i + 1];
        if (!cfin(a) || !cfin(b)) continue;
        const tests = [['re', a.im * b.im < 0, fRe], ['im', a.re * b.re < 0, fIm], ['gc', (cabs(a) - 1) * (cabs(b) - 1) < 0, fG]];
        for (const [kind, hit, f] of tests) {
          if (!hit || cnt[kind] >= 40) continue;
          cnt[kind]++;
          const wc = bisect(f, w[i], w[i + 1]);
          const v = S.L(C(0, wc));
          if (!cfin(v)) continue;
          if (kind === 're') { if (cabs(v) > 1e-4) realX.push({ w: wc, L: v }); }
          else if (kind === 'im') { if (cabs(v) > 1e-4) imagX.push({ w: wc, L: v }); }
          else gainX.push({ w: wc, L: v, pm: wrap180(carg(v) * 180 / Math.PI + 180) });
        }
      }
    }
    const byW = (a, b) => a.w - b.w;
    realX.sort(byW); imagX.sort(byW); gainX.sort(byW);
    const phaseX = realX.filter(c => c.L.re < 0).map(c => { const gm = -1 / c.L.re; return { w: c.w, L: c.L, gm, gmDb: 20 * log10(gm) }; });
    res.realX = realX.slice(0, 12); res.imagX = imagX.slice(0, 12); res.gainX = gainX; res.phaseX = phaseX;
    res.gm = phaseX.length ? phaseX.reduce((a, b) => (Math.abs(b.gmDb) < Math.abs(a.gmDb) ? b : a)) : null;
    res.pm = gainX.length ? gainX.reduce((a, b) => (Math.abs(b.pm) < Math.abs(a.pm) ? b : a)) : null;
  }
  function endpoints(S) {
    const n = S.type, k = S.kdc;
    const ang0 = (k > 0 ? 0 : -180) - 90 * n;
    let start;
    if (n > 0) start = `|L| → ∞ along ${angStr(ang0)}`;
    else if (n === 0) start = `L(j0) = ${fmt(k)} (a finite point on the ${k > 0 ? 'positive' : 'negative'} real axis)`;
    else start = `starts at the origin, leaving along ${angStr(ang0)}`;
    const angI = (S.khf > 0 ? 0 : -180) - 90 * S.rel;
    let end;
    if (S.rel > 0 && S.T > 0) end = 'spirals into the origin (the delay keeps adding −ωT of phase)';
    else if (S.rel > 0) end = `L → 0, entering the origin along ${angStr(angI)}  [−90° × (n − m) = −90° × ${S.rel}]`;
    else end = `L(j∞) = ${fmt(S.khf)} (biproper: n = m)`;
    return { start, end, ang0, angI };
  }
  function bode(S, n = 1200) {
    let w = logspace(log10(S.fmin / 100), log10(S.fmax * 100), n);
    for (const wk of S.axisW) w = w.filter(x => Math.abs(x - wk) > 1e-7 * wk);
    const L = w.map(x => S.L(C(0, x)));
    const mag = L.map(v => 20 * log10(Math.max(cabs(v), 1e-300)));
    const ph = [];
    let prev = null, off = 0;
    for (const v of L) {
      const a = carg(v);
      if (prev !== null) { let d = a - prev; while (d > Math.PI) { off -= 2 * Math.PI; d -= 2 * Math.PI; } while (d < -Math.PI) { off += 2 * Math.PI; d += 2 * Math.PI; } }
      prev = a; ph.push((a + off) * 180 / Math.PI);
    }
    const phi0 = (S.kdc > 0 ? 0 : -180) - 90 * S.type;
    const sh = 360 * Math.round((phi0 - ph[0]) / 360);
    const phase = ph.map(x => x + sh);
    const corners = [];
    for (const [kind, rs, sgn] of [['pole', S.poles, -1], ['zero', S.zeros, 1]]) {
      for (const r of rs) {
        if (cabs(r) <= 1e-9) continue;
        if (Math.abs(r.im) > 1e-9 * Math.max(1, cabs(r))) { if (r.im > 0) corners.push({ w: cabs(r), order: 2 * sgn, kind: `complex ${kind} pair`, zeta: -r.re / cabs(r) }); }
        else corners.push({ w: cabs(r), order: sgn, kind: `real ${kind}`, zeta: null });
      }
    }
    corners.sort((a, b) => a.w - b.w);
    const asym = w.map(x => { let v = 20 * log10(Math.abs(S.kdc)) - 20 * S.type * log10(x); for (const c of corners) v += c.order * 20 * log10(Math.max(x / c.w, 1)); return v; });
    return { w, L, mag, phase, asym, corners };
  }
  const phaseAt = (bd, w) => {
    const lw = log10(w), xs = bd.w;
    if (w <= xs[0]) return bd.phase[0];
    if (w >= xs[xs.length - 1]) return bd.phase[xs.length - 1];
    let lo = 0, hi = xs.length - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] < w) lo = m; else hi = m; }
    const t = (lw - log10(xs[lo])) / (log10(xs[hi]) - log10(xs[lo]));
    return bd.phase[lo] + t * (bd.phase[hi] - bd.phase[lo]);
  };

  // ---------------- stability versus K ----------------
  function isLinearInK(expr) {
    let t1, t2;
    try { t1 = parseTF(expr, 1).tf; t2 = parseTF(expr, 2).tf; } catch (e) { return false; }
    const pts = [C(0.3, 0.7), C(1.1, 2.3), C(-0.4, 1.9), C(2.5, 0.2)];
    return pts.every(s => {
      const v1 = cdiv(polyvalC(t1.num, s), polyvalC(t1.den, s)), v2 = cdiv(polyvalC(t2.num, s), polyvalC(t2.den, s));
      return cabs(csub(v2, cscale(v1, 2))) <= 1e-8 * (1 + cabs(v2));
    });
  }
  function kSweep(expr, T = 0, kmin = 1e-3, kmax = 1e5, n = 420) {
    const linear = isLinearInK(expr);
    const out = { ok: false, linear, msg: '', intervals: [], crit: [], base: null, baseRes: null };
    let Zfun;
    if (T === 0) {
      Zfun = K => {
        let tf = cancelCommon(parseTF(expr, K).tf).tf;
        const ch = trim(padd(tf.den, tf.num));
        if (ch.length < 2) return 0;
        const r = roots(ch);
        const tol = z => 1e-7 * Math.max(1, cabs(z));
        const rhp = r.filter(z => z.re > tol(z)).length, ax = r.filter(z => Math.abs(z.re) <= tol(z)).length;
        return rhp + (ax ? 0.5 : 0);
      };
      out.method = 'roots of the characteristic equation 1 + G(s)H(s) = 0';
    } else if (linear) {
      const base = fromExpr(expr, 1, T), br = nyquist(base), Lc = br.Lclosed;
      let peak = 0; for (const v of Lc) if (cfin(v)) peak = Math.max(peak, cabs(v));
      kmax = Math.min(kmax, 30 / Math.max(peak, 1e-12));
      kmin = Math.min(kmin, kmax / 1e3);
      Zfun = K => {
        let wsum = 0;
        for (let i = 0; i < Lc.length; i++) {
          const a = Lc[i], b = Lc[(i + 1) % Lc.length];
          const Fa = C(a.re + 1 / K, a.im), Fb = C(b.re + 1 / K, b.im);
          if (cfin(Fa) && cfin(Fb)) wsum += angDiff(Fa, Fb);
        }
        return base.P + Math.round(-wsum / (2 * Math.PI));
      };
      out.method = `winding of L₁(jω) around −1/K (Nyquist, with delay; K ≤ ${fmt(kmax)})`;
    } else {
      out.msg = 'With a time delay, the K-sweep needs K to appear as an overall gain (e.g. K/(s+1)). Rewrite the expression or set the delay to 0.';
      return out;
    }
    const Ks = logspace(log10(kmin), log10(kmax), n);
    let Z;
    try { Z = Ks.map(Zfun); } catch (e) { out.msg = `Sweep failed: ${e.message}`; return out; }
    const crit = [];
    for (let i = 0; i < Ks.length - 1; i++) {
      if (Z[i] === Z[i + 1]) continue;
      let a = log10(Ks[i]), b = log10(Ks[i + 1]);
      for (let k = 0; k < 40; k++) { const m = 0.5 * (a + b); if (Zfun(10 ** m) === Z[i]) a = m; else b = m; }
      crit.push(10 ** (0.5 * (a + b)));
    }
    const intervals = [];
    for (let i = 0; i < Ks.length;) {
      if (Z[i] === 0) {
        let j = i; while (j + 1 < Ks.length && Z[j + 1] === 0) j++;
        const lo = i === 0 ? null : (crit.find(c => Ks[i - 1] <= c && c <= Ks[i]) ?? Ks[i]);
        const hi = j === Ks.length - 1 ? null : (crit.find(c => Ks[j] <= c && c <= Ks[j + 1]) ?? Ks[j]);
        intervals.push([lo, hi]); i = j + 1;
      } else i++;
    }
    Object.assign(out, { ok: true, Ks, Z, crit, intervals, kmin, kmax });
    if (linear) { try { out.base = fromExpr(expr, 1, T); out.baseRes = nyquist(out.base); } catch (e) { out.base = null; } }
    return out;
  }
  function intervalStr([lo, hi], kmin, kmax) {
    if (lo == null && hi == null) return `stable for every K in [${fmt(kmin)}, ${fmt(kmax)}] (all K > 0 tested)`;
    if (lo == null) return `0 < K < ${fmt(hi)}`;
    if (hi == null) return `K > ${fmt(lo)}`;
    return `${fmt(lo)} < K < ${fmt(hi)}`;
  }

  // ---------------- principle of argument ----------------
  // axisY: imaginary parts of poles/zeros on the jω-axis; the D-contour detours round them on the right
  function contourPoints(shape, c, r, n = 1600, axisY = [], epsMax = Infinity) {
    if (shape === 'circle') return linspace(0, 2 * Math.PI, n + 1).slice(0, n).map(t => cadd(c, cscale(cexp(C(0, -t)), r)));
    const m = n >> 1, up = [];
    const ys = [...new Set(axisY.filter(y => Math.abs(y) < 0.98 * r).map(y => +y.toFixed(9)))].sort((a, b) => a - b);
    let gap = r;
    ys.forEach((y, i) => { gap = Math.min(gap, y + r, r - y, i ? y - ys[i - 1] : Infinity); });
    const eps = Math.min(0.04 * r, 0.3 * gap, epsMax);
    const seg = (a, b) => { const k = Math.max(2, Math.round(m * (b - a) / (2 * r))); linspace(a, b, k + 1).slice(0, k).forEach(y => up.push(C(0, y))); };
    let start = -r;
    for (const y of ys) {
      seg(start, y - eps);
      linspace(-Math.PI / 2, Math.PI / 2, 61).slice(0, 60).forEach(t => up.push(cadd(C(0, y), cscale(cexp(C(0, t)), eps))));
      start = y + eps;
    }
    seg(start, r);
    const arc = linspace(Math.PI / 2, -Math.PI / 2, n - m + 1).slice(0, n - m).map(t => cscale(cexp(C(0, t)), r));
    return up.concat(arc);
  }
  const onAxis = q => Math.abs(q.re) <= 1e-6 * Math.max(1, cabs(q));
  const inside = (shape, c, r, q) => (shape === 'circle' ? cabs(csub(q, c)) < r : !onAxis(q) && q.re > 0 && cabs(q) < r);

  // ---------------- quiz ----------------
  const TOPICS = ['All topics (mixed PYQ style)', 'Encirclements & Z = P + N', 'Stability from a Nyquist plot', 'Identify the polar plot',
    'Real-axis crossing & gain margin', 'Phase margin', 'Range of K for stability', 'Start / end of the plot (system type)'];
  const pick = a => a[Math.floor(Math.random() * a.length)];
  const shuffle = a => { a = [...a]; for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(Math.random() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };
  const sample = (a, k) => shuffle(a).slice(0, k);
  const r2 = (x, d) => Math.round(x * 10 ** d) / 10 ** d;
  function mcq(correct, distractors, f = String) {
    const opts = [f(correct)];
    for (const d of distractors) { const t = f(d); if (!opts.includes(t)) opts.push(t); if (opts.length === 4) break; }
    for (let k = 1; opts.length < 4 && k < 200; k++) { const t = typeof correct === 'number' ? f(correct + k) : `None of these (${k})`; if (!opts.includes(t)) opts.push(t); }
    const first = opts[0], sh = shuffle(opts);
    return { options: sh, answer: sh.indexOf(first) };
  }
  const sgn = n => (n >= 0 ? `+${n}` : `${n}`);
  function qConcept() {
    let P, n, cw, N, Z;
    do { P = pick([0, 1, 1, 2, 2, 3]); n = pick([0, 1, 2]); cw = Math.random() < 0.5; N = cw ? n : -n; Z = P + N; } while (Z < 0);
    const d = cw ? 'clockwise' : 'counter-clockwise';
    if (Math.random() < 0.6) {
      const m = mcq(Z, [P - N, Math.abs(N), P, Z + 1, Z + 2, Math.max(Z - 1, 0)]);
      return { topic: TOPICS[1], plot: 'none', systems: [], ...m,
        text: `The open-loop transfer function G(s)H(s) of a unity-feedback system has ${P} pole(s) in the right half of the s-plane and none on the jω-axis. Its complete Nyquist plot encircles the point (−1 + j0) ${n} time(s) in the ${d} direction.\n\nThe number of closed-loop poles in the right half s-plane is:`,
        explanation: `Nyquist criterion:  Z = P + N, where N = net CLOCKWISE encirclements of −1 + j0.\nHere P = ${P}, and ${n} ${d} encirclement(s) ⇒ N = ${sgn(N)}.\nZ = ${P} + (${N}) = ${Z}.\n⇒ ${Z === 0 ? 'The closed loop is STABLE.' : `${Z} closed-loop pole(s) in the RHP ⇒ UNSTABLE.`}\n\nTrap: some books define N as counter-clockwise encirclements and write Z = P − N. Both give the same answer — just stay consistent with ONE convention.` };
    }
    const correct = P === 0 ? 'Not at all' : `${P} time(s) counter-clockwise`;
    const m = mcq(correct, [P ? `${P} time(s) clockwise` : 'Once clockwise', `${P + 1} time(s) counter-clockwise`, P ? 'Not at all' : 'Once counter-clockwise', `${Math.max(P - 1, 1)} time(s) clockwise`]);
    return { topic: TOPICS[1], plot: 'none', systems: [], ...m,
      text: `An open-loop system has P = ${P} pole(s) in the right half s-plane (none on the jω-axis). For the CLOSED loop to be stable, the Nyquist plot of G(s)H(s) must encircle −1 + j0:`,
      explanation: `Stability needs Z = 0.  Z = P + N ⇒ N = −P = ${-P}.\nA negative N means counter-clockwise encirclements, so the plot must encircle −1 + j0 ${P === 0 ? 'zero times' : `${P} time(s) counter-clockwise`}.\nOpen-loop UNSTABLE systems can still be closed-loop stable — that is exactly what the counter-clockwise encirclements tell you.` };
  }
  const FROM_PLOT = [['K/(s*(s+1)*(s+2))', [2, 4, 10, 15]], ['K*(s+1)/(s*(s-1))', [0.5, 2, 5]], ['K/(s^2*(s+1))', [1, 5]], ['K*(s+3)/((s-1)*(s+5))', [1, 4, 10]],
    ['K/((s+1)*(s+2)*(s+3))', [20, 100, 200]], ['K*(s+2)/((s+1)*(s-1))', [0.25, 2]], ['K/((s-1)*(s+2)*(s+3))', [3, 8, 20]], ['K*(s+2)/(s*(s+1)*(s+5))', [5, 60]]];
  function qFromPlot() {
    for (let t = 0; t < 30; t++) {
      const [expr, ks] = pick(FROM_PLOT), K = pick(ks);
      const S = fromExpr(expr, K), r = nyquist(S);
      if (r.marginal || r.Z < 0 || r.Z > 3 || (r.char && r.Z !== r.Zpoly)) continue;
      const d = r.N > 0 ? 'clockwise' : 'counter-clockwise';
      return { topic: TOPICS[2], plot: 'nyquist', systems: [[expr, K, 0]], load: [expr, K, 0], options: ['0', '1', '2', '3'], answer: r.Z,
        text: `The COMPLETE Nyquist plot (ω from −∞ to +∞, including the arcs from indentations) of a loop transfer function G(s)H(s) is shown. The open-loop transfer function has P = ${S.P} pole(s) in the right-half s-plane.\n\nHow many closed-loop poles lie in the right-half s-plane?`,
        explanation: `Count the net encirclements of −1 + j0 (red ✕) following the arrows:\n  N = ${sgn(r.N)}  ${r.N ? `(${Math.abs(r.N)} ${d} encirclement(s))` : '(no net encirclement)'}\nZ = P + N = ${S.P} + (${r.N}) = ${r.Z}  ⇒  ${r.Z === 0 ? 'closed loop STABLE' : 'closed loop UNSTABLE'}.\n\n(The plot was of  G(s)H(s) = ${expr.replace(/K/g, fmt(K))}.)\nTip: draw a ray from −1 + j0 to infinity and count signed crossings of the curve: clockwise = +1, counter-clockwise = −1.` };
    }
    return qConcept();
  }
  const POLAR = [
    ['1/(s+1)', 'Type 0, 1st order: semicircle in the 4th quadrant from 1 to the origin (ends at −90°).'],
    ['1/((s+1)*(s+2))', 'Type 0, 2nd order: starts at 0.5 on the real axis, passes through the 4th and 3rd quadrants, ends at −180°; never crosses the negative real axis.'],
    ['6/((s+1)*(s+2)*(s+3))', 'Type 0, 3rd order: starts at 1, crosses the negative real axis (at −0.1) and enters the origin from −270°.'],
    ['1/(s*(s+1))', 'Type 1, 2nd order: starts at ∞ along −90° with an asymptote Re = −1, ends at the origin along −180°.'],
    ['2/(s*(s+1)*(s+2))', 'Type 1, 3rd order: starts at ∞ along −90°, crosses the negative real axis at −1/3, ends at −270°.'],
    ['1/(s^2*(s+1))', 'Type 2, 3rd order: starts at ∞ along −180°, stays in the 2nd quadrant, ends at −270°.'],
    ['(1-s)/(1+s)', 'All-pass (non-minimum phase): |L| = 1 always, a semicircle from +1 through −j to −1.'],
    ['5*(s+0.2)/(s*(s+1)*(s+2))', 'Type 1 with a zero: starts at ∞ along −90°, the zero adds phase lead; ends at −180° (n − m = 2).'],
    ['1/(s*(s+1)*(s+2)*(s+3))', 'Type 1, 4th order: starts at ∞ along −90°, crosses both real and imaginary axes, ends at −360°.']];
  function qIdentify() {
    const picks = sample([...POLAR.keys()], 4), correct = picks[0], order = shuffle(picks), L = ['(A)', '(B)', '(C)', '(D)'];
    const [expr, desc] = POLAR[correct], ans = order.indexOf(correct);
    return { topic: TOPICS[3], plot: 'polar4', options: L, answer: ans, systems: order.map(k => [POLAR[k][0], 1, 0]), load: [expr, 1, 0],
      text: `Which of the polar plots (ω from 0⁺ to +∞) belongs to\n\n        G(s)H(s) = ${expr.replace(/\*/g, '·')}  ?\n\nCheck: (1) where it starts as ω → 0⁺ (system type), (2) the angle at which it ends (−90° × (n − m)), (3) whether it crosses the negative real axis.`,
      explanation: `Correct: ${L[ans]}.\n${desc}\n\nThe other plots were:\n` + order.map((k, i) => (k === correct ? null : `  ${L[i]}  ${POLAR[k][0].replace(/\*/g, '·')}`)).filter(Boolean).join('\n') };
  }
  function famType1() { const [a, b] = sample([1, 2, 3, 4, 5, 10], 2).sort((x, y) => x - y), K = pick([1, 2, 5, 10, 20]); return { fam: 1, a, b, K, expr: `${K}/(s*(s+${a})*(s+${b}))`, pretty: `${K} / [s(s+${a})(s+${b})]` }; }
  function famType0() { const [a, b, c] = sample([1, 2, 3, 4, 5], 3).sort((x, y) => x - y), K = pick([5, 10, 20, 50, 100]); return { fam: 0, a, b, c, K, expr: `${K}/((s+${a})*(s+${b})*(s+${c}))`, pretty: `${K} / [(s+${a})(s+${b})(s+${c})]` }; }
  function qCrossing() {
    const f = pick([famType1, famType0])(), K = f.K;
    let wpc, x, deriv;
    if (f.fam === 1) {
      const { a, b } = f; wpc = Math.sqrt(a * b); x = -K / (a * b * (a + b));
      deriv = `L(jω) = ${K} / [jω(jω+${a})(jω+${b})].  Denominator = −${a + b}ω² + jω(${a * b} − ω²).\nIm = 0  ⇒  ω²_pc = ${a}·${b} = ${a * b}  ⇒  ω_pc = ${fmt(wpc)} rad/s.\nThen L(jω_pc) = −${K} / (${a}·${b}·(${a}+${b})) = ${fmt(x)}.`;
    } else {
      const { a, b, c } = f, s1 = a + b + c, s2 = a * b + b * c + c * a, s3 = a * b * c; wpc = Math.sqrt(s2); x = K / (s3 - s1 * s2);
      deriv = `Denominator = s³ + ${s1}s² + ${s2}s + ${s3}.  At s = jω: (${s3} − ${s1}ω²) + jω(${s2} − ω²).\nIm = 0  ⇒  ω²_pc = ${s2}  ⇒  ω_pc = ${fmt(wpc)} rad/s.\nReal part = ${s3} − ${s1}·${s2} = ${s3 - s1 * s2}  ⇒  L(jω_pc) = ${K}/(${s3 - s1 * s2}) = ${fmt(x)}.`;
    }
    const gm = -1 / x, gmDb = 20 * log10(gm), sel = Math.random();
    let text, m;
    if (sel < 0.4) { text = `For the open-loop transfer function  G(s)H(s) = ${f.pretty}, the polar (Nyquist) plot intersects the negative real axis at:`; m = mcq(r2(x, 4), [r2(2 * x, 4), r2(x / 2, 4), r2(-K / ((f.a || 1) * (f.b || 1)), 4), r2(3 * x, 4), r2(1.5 * x, 4)], v => fmt(v)); }
    else if (sel < 0.7) { text = `The gain margin (in dB) of the unity-feedback system with  G(s) = ${f.pretty}  is approximately:`; m = mcq(r2(gmDb, 2), [r2(-gmDb, 2), r2(gmDb + 6.02, 2), r2(gmDb - 6.02, 2), r2(2 * gmDb, 2), r2(gmDb + 3, 2)], v => `${fmt(v, 3)} dB`); }
    else { text = `The phase-crossover frequency of  G(s)H(s) = ${f.pretty}  is:`; m = mcq(r2(wpc, 3), [r2(2 * wpc, 3), r2(wpc / 2, 3), r2(wpc ** 2, 3), r2(Math.sqrt(wpc), 3)], v => `${fmt(v)} rad/s`); }
    return { topic: TOPICS[4], plot: 'none', systems: [[f.expr, 1, 0]], load: [f.expr, 1, 0], text, ...m,
      explanation: `${deriv}\n\nGain margin GM = 1/|L(jω_pc)| = ${fmt(gm)}  =  20·log₁₀(${fmt(gm)}) = ${fmt(gmDb)} dB.\nCritical gain: the plot would pass through −1 if K were multiplied by ${fmt(gm)}, i.e. K_crit = ${fmt(K * gm)}.\n${gm > 1 ? 'GM > 1 (positive dB) ⇒ stable (minimum-phase, open-loop stable system).' : 'GM < 1 (negative dB) ⇒ unstable.'}` };
  }
  function qPhaseMargin() {
    const a = pick([1, 2, 4, 5, 10]), K = pick([1, 2, 5, 10, 20, 50]);
    const w2 = (-a * a + Math.sqrt(a ** 4 + 4 * K * K)) / 2, wgc = Math.sqrt(w2), pm = Math.atan(a / wgc) * 180 / Math.PI;
    const expr = `${K}/(s*(s+${a}))`;
    const m = mcq(r2(pm, 1), [r2(90 - pm, 1), r2(pm + 12, 1), r2(Math.max(pm - 12, 2), 1), r2(180 - pm, 1), r2(pm / 2, 1)], v => `${fmt(v, 3)}°`);
    return { topic: TOPICS[5], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
      text: `For the unity-feedback system with open-loop transfer function  G(s) = ${K} / [s(s+${a})], the phase margin is approximately:`,
      explanation: `|G(jω)| = ${K} / (ω·√(ω² + ${a * a})) = 1  ⇒  ω⁴ + ${a * a}ω² − ${K * K} = 0\n⇒ ω²_gc = [−${a * a} + √(${a ** 4} + ${4 * K * K})]/2 = ${fmt(w2)}  ⇒  ω_gc = ${fmt(wgc)} rad/s.\n∠G(jω_gc) = −90° − tan⁻¹(ω_gc/${a}) = ${fmt(-90 - Math.atan(wgc / a) * 180 / Math.PI)}°.\nPM = 180° + ∠G(jω_gc) = ${fmt(pm)}°   (= tan⁻¹(${a}/ω_gc)).\nA 2nd-order type-1 system has GM = ∞ (phase never reaches −180°), so PM is the useful margin.` };
  }
  function qKRange() {
    const c = Math.random();
    if (c < 0.4) {
      const [a, b] = sample([1, 2, 3, 4, 5, 10], 2).sort((x, y) => x - y), Kc = a * b * (a + b), expr = `K/(s*(s+${a})*(s+${b}))`;
      const m = mcq(`0 < K < ${Kc}`, [`0 < K < ${a * b}`, `0 < K < ${a + b}`, `K > ${Kc}`, `0 < K < ${Math.floor(Kc / 2) || 1}`, `0 < K < ${2 * Kc}`]);
      return { topic: TOPICS[6], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
        text: `The range of K (> 0) for which the unity-feedback system with G(s) = K / [s(s+${a})(s+${b})] is stable:`,
        explanation: `Nyquist: L(jω_pc) = −K/(${a}·${b}·${a + b}) = −K/${Kc} at ω_pc = √${a * b}.\nStability (P = 0) needs no encirclement of −1 ⇒ K/${Kc} < 1 ⇒ 0 < K < ${Kc}.\n(Routh check: s³ + ${a + b}s² + ${a * b}s + K ⇒ ${a + b}·${a * b} > K.)` };
    }
    if (c < 0.75) {
      const [a, b, cc] = sample([1, 2, 3, 4, 5], 3).sort((x, y) => x - y), s1 = a + b + cc, s2 = a * b + b * cc + cc * a, s3 = a * b * cc, Kc = s1 * s2 - s3, expr = `K/((s+${a})*(s+${b})*(s+${cc}))`;
      const m = mcq(`0 < K < ${Kc}`, [`0 < K < ${s1 * s2}`, `0 < K < ${s3}`, `K > ${Kc}`, `0 < K < ${Kc + s3}`]);
      return { topic: TOPICS[6], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
        text: `The range of K (> 0) for closed-loop stability of G(s)H(s) = K / [(s+${a})(s+${b})(s+${cc})]:`,
        explanation: `Characteristic equation: s³ + ${s1}s² + ${s2}s + (${s3} + K) = 0.\nNyquist: the plot crosses the negative real axis at K/(${s3} − ${s1}·${s2}) = −K/${Kc} (ω_pc = √${s2}).\nNo encirclement of −1 ⇒ K/${Kc} < 1 ⇒ 0 < K < ${Kc}.` };
    }
    const a = pick([1, 2, 3]), cc = pick([1, 2, 4, 5]), expr = `K*(s+${cc})/(s*(s-${a}))`;
    const m = mcq(`K > ${a}`, [`0 < K < ${a}`, `K > ${cc}`, `K > ${a * cc}`, `K > ${a + cc}`]);
    return { topic: TOPICS[6], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
      text: `G(s)H(s) = K(s+${cc}) / [s(s−${a})] is open-loop UNSTABLE (P = 1). The closed loop is stable for:`,
      explanation: `Characteristic equation: s² + (K − ${a})s + ${cc}K = 0 ⇒ stable iff K > ${a}.\nNyquist view: P = 1, so we need N = −1 (one counter-clockwise encirclement of −1). That happens only once the plot's negative-real-axis crossing goes beyond −1, i.e. K > ${a}.\nLesson: an open-loop unstable system can be closed-loop stable!` };
  }
  function qStartEnd() {
    const n = pick([0, 1, 1, 2, 2, 3]), q = pick([1, 2, 3]), zz = q >= 2 ? pick([0, 0, 1]) : 0;
    const poles = sample([1, 2, 3, 4, 5, 10], q), zero = zz ? pick([0.5, 6, 8]) : null;
    const num = zero ? `(s+${zero})` : '1';
    const den = (n === 1 ? 's' : n > 1 ? `s^${n}` : '') + poles.map(p => `(s+${p})`).join('');
    const pretty = `10${zero ? num : ''} / [${den}]`;
    const expr = `10*${num}/(` + [...(n ? [`s^${n}`] : []), ...poles.map(p => `(s+${p})`)].join('*') + ')';
    const r = n + q - zz;
    if (Math.random() < 0.5) {
      const names = ['At a finite point on the positive real axis', 'At infinity, asymptotic to the −90° direction', 'At infinity, along the −180° direction', 'At infinity, along the −270° direction (+90°)'];
      const m = mcq(names[n], [...names.filter((_, k) => k !== n), 'At the origin']);
      return { topic: TOPICS[7], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
        text: `As ω → 0⁺, the polar plot of  G(s)H(s) = ${pretty}  starts:`,
        explanation: `Low-frequency rule: L(jω) ≈ K_dc /(jω)^type.  Type = number of poles at s = 0 = ${n}.\nType 0 → finite point K_dc on the real axis; Type 1 → ∞ ∠−90°; Type 2 → ∞ ∠−180°; Type 3 → ∞ ∠−270°.\nIntegrators (poles at the origin) make the magnitude infinite at ω → 0⁺ and also create the infinite-radius arcs in the complete Nyquist plot.` };
    }
    const m = mcq(`The origin, tangent to ${fmt(-90 * r)}°`, [1, 2, 3, 4, 5].filter(k => k !== r).map(k => `The origin, tangent to ${fmt(-90 * k)}°`).concat(['A finite point on the negative real axis']));
    return { topic: TOPICS[7], plot: 'none', systems: [[expr, 1, 0]], load: [expr, 1, 0], ...m,
      text: `As ω → ∞, the polar plot of  G(s)H(s) = ${pretty}  terminates at:`,
      explanation: `High-frequency rule: L(jω) ≈ K/(jω)^(n−m), so |L| → 0 and ∠L → −90°·(n − m).\nHere n (poles) = ${n + q}, m (zeros) = ${zz}, so n − m = ${r} ⇒ it enters the origin along ${fmt(-90 * r)}°  (${angStr(-90 * r)}).` };
  }
  const GEN = { [TOPICS[1]]: qConcept, [TOPICS[2]]: qFromPlot, [TOPICS[3]]: qIdentify, [TOPICS[4]]: qCrossing, [TOPICS[5]]: qPhaseMargin, [TOPICS[6]]: qKRange, [TOPICS[7]]: qStartEnd };
  const makeQuestion = topic => (GEN[topic] || GEN[pick(Object.keys(GEN))])();

  const PRESETS = [
    ['Type 1, 3rd order — K/[s(s+1)(s+2)]', 'K/(s*(s+1)*(s+2))', 2, 0, 'Crosses the −ve real axis at −K/6 ⇒ stable for 0 < K < 6. Try K = 10 to see 2 clockwise encirclements.'],
    ['Type 0, 3rd order — K/[(s+1)(s+2)(s+3)]', 'K/((s+1)*(s+2)*(s+3))', 20, 0, 'Starts at K/6, crosses at −K/60 ⇒ stable for 0 < K < 60.'],
    ['Type 2, always unstable — K/[s²(s+1)]', 'K/(s^2*(s+1))', 1, 0, 'The double integrator gives a 360° infinite arc: Z = 2 for every K > 0.'],
    ['Type 2 with zero — K(s+1)/[s²(s+10)]', 'K*(s+1)/(s^2*(s+10))', 10, 0, 'The zero adds lead so the plot stays clear of −1 ⇒ stable for all K > 0.'],
    ['Open-loop unstable — K(s+1)/[s(s−1)]', 'K*(s+1)/(s*(s-1))', 2, 0, 'P = 1. Needs one CCW encirclement: stable for K > 1. Try K = 0.5.'],
    ['Open-loop unstable — K(s+3)/[(s−1)(s+5)]', 'K*(s+3)/((s-1)*(s+5))', 4, 0, 'P = 1 and stable for K > 5/3: the CCW encirclement appears as K grows.'],
    ['Conditionally stable, P = 1 — K/[(s−1)(s+2)(s+3)]', 'K/((s-1)*(s+2)*(s+3))', 8, 0, 'Stable only for 6 < K < 10 — both too little and too much gain are unstable.'],
    ['Transport delay — K e^(−sT)/(s+1)', 'K/(s+1)', 2, 1, 'The delay adds −ωT phase: the plot spirals. Critical K ≈ 2.26 for T = 1.'],
    ['Poles on the jω-axis — K/[(s²+4)(s+1)]', 'K/((s^2+4)*(s+1))', 1, 0, 'Indentations around ±j2 create infinite arcs at ω = 2 rad/s.'],
    ['Non-minimum phase — K(2−s)/[s(s+1)]', 'K*(2-s)/(s*(s+1))', 0.3, 0, 'The RHP zero adds phase LAG. Crosses at −K ⇒ stable for 0 < K < 1.'],
    ['Lead-compensated — K(s+2)/[s(s+1)(s+5)(s+10)]', 'K*(s+2)/(s*(s+1)*(s+5)*(s+10))', 50, 0, 'A zero improves the phase margin compared with the plain 4th-order system.'],
    ['All-pass — K(1−s)/(1+s)', 'K*(1-s)/(1+s)', 0.5, 0, '|L| = K at every ω — a circle of radius K from +K (ω = 0) to −K (ω = ∞).']];

  return { C, cadd, csub, cmul, cdiv, cabs, carg, cexp, cscale, cfin, angDiff, polyvalC, fmt, wrap180, angStr, rootsStr, polyStr, roots, trim, padd,
    parseTF, TF, makeSystem, fromExpr, nyquist, endpoints, bode, phaseAt, isLinearInK, kSweep, intervalStr, contourPoints, inside, TOPICS, makeQuestion, PRESETS };
})();
if (typeof module !== 'undefined') module.exports = GCL;
