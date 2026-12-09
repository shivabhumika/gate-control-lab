(() => {
  'use strict';
  const G = GCL, C = G.C, fmt = G.fmt;
  const $ = s => document.querySelector(s);
  const $$ = s => [...document.querySelectorAll(s)];
  const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
  const FONT = 'system-ui, -apple-system, "Segoe UI", Roboto, Arial, sans-serif';
  const lg = Math.log10;
  const sgnN = n => (n > 0 ? `+${n}` : `${n}`);

  // ---------------- palette (resolved for canvas) ----------------
  const P = {};
  function readPalette() { for (const el of $('#palette').children) P[el.dataset.k] = getComputedStyle(el).color; }
  readPalette();

  // ---------------- figures ----------------
  const figs = [];
  function Fig(sel, render) {
    const el = $(sel), cv = el.querySelector('canvas');
    const f = { el, cv, view: null, ax: null, raf: 0 };
    f.draw = () => {
      if (f.raf) return;
      f.raf = requestAnimationFrame(() => {
        f.raf = 0;
        const W = el.clientWidth, H = el.clientHeight;
        if (!W || !H) return;
        const r = window.devicePixelRatio || 1, cw = Math.round(W * r), ch = Math.round(H * r);
        if (cv.width !== cw || cv.height !== ch) { cv.width = cw; cv.height = ch; }
        const ctx = cv.getContext('2d');
        ctx.setTransform(r, 0, 0, r, 0, 0);
        ctx.clearRect(0, 0, W, H);
        f.W = W; f.H = H;
        try { render(ctx, W, H, f); } catch (e) { console.error(e); }
      });
    };
    const ro = new ResizeObserver(() => f.draw());
    ro.observe(el);
    figs.push(f);
    return f;
  }
  const redrawAll = () => figs.forEach(f => f.draw());
  const themeObs = new MutationObserver(() => { readPalette(); redrawAll(); });
  themeObs.observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme', 'class', 'style'] });
  const mq = matchMedia('(prefers-color-scheme: dark)');
  if (mq.addEventListener) mq.addEventListener('change', () => { readPalette(); redrawAll(); });
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(redrawAll);

  // ---------------- axes and marks ----------------
  function niceStep(span, n) { const raw = span / Math.max(n, 1), p = 10 ** Math.floor(lg(raw)), m = raw / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p; }
  function ticks(a, b, n) { const st = niceStep(b - a, n), out = []; for (let i = Math.ceil(a / st - 1e-9); i * st <= b + st * 1e-9; i++) out.push(i * st); return { major: out, step: st }; }
  function tickLabel(v, step) { if (Math.abs(v) < step * 1e-6) return '0'; const d = Math.max(0, -Math.floor(lg(step) + 1e-9)); return v.toFixed(Math.min(d, 6)).replace('-', '−'); }
  const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
  const logLabel = k => (k >= -3 && k <= 3 ? String(Number((10 ** k).toPrecision(1))) : '10' + String(k).split('').map(c => SUP[c]).join(''));
  const clip = (ctx, b) => { ctx.beginPath(); ctx.rect(b.x, b.y, b.w, b.h); ctx.clip(); };

  function axes(ctx, box, view, o = {}) {
    let { x0, x1, y0, y1 } = view;
    if (!(x1 > x0)) x1 = x0 + 1;
    if (!(y1 > y0)) y1 = y0 + 1;
    if (o.equal) {
      const sx = (x1 - x0) / box.w, sy = (y1 - y0) / box.h;
      if (sx > sy) { const c = (y0 + y1) / 2, h = sx * box.h / 2; y0 = c - h; y1 = c + h; }
      else { const c = (x0 + x1) / 2, w = sy * box.w / 2; x0 = c - w; x1 = c + w; }
    }
    const X = x => box.x + (x - x0) / (x1 - x0) * box.w;
    const Y = y => box.y + box.h - (y - y0) / (y1 - y0) * box.h;
    const ax = { box, x0, x1, y0, y1, X, Y, invX: px => x0 + (px - box.x) / box.w * (x1 - x0), invY: py => y0 + (box.y + box.h - py) / box.h * (y1 - y0) };
    const fs = o.small ? 11 : 12;
    let xt;
    if (o.logx) {
      const major = [], minor = [];
      for (let k = Math.floor(x0); k <= Math.ceil(x1); k++) { if (k >= x0 - 1e-9 && k <= x1 + 1e-9) major.push(k); for (let m = 2; m < 10; m++) minor.push(k + lg(m)); }
      xt = { major, minor };
    } else {
      const t = ticks(x0, x1, Math.max(2, Math.floor(box.w / (o.small ? 55 : 80)))), ms = t.step / 5, minor = [];
      for (let i = Math.ceil(x0 / ms); i * ms <= x1; i++) minor.push(i * ms);
      xt = { major: t.major, minor, step: t.step };
    }
    const yt = ticks(y0, y1, Math.max(2, Math.floor(box.h / (o.small ? 30 : 46)))), yms = yt.step / 5, yminor = [];
    for (let i = Math.ceil(y0 / yms); i * yms <= y1; i++) yminor.push(i * yms);
    ctx.save();
    ctx.fillStyle = P.bg; ctx.fillRect(box.x, box.y, box.w, box.h);
    clip(ctx, box);
    ctx.lineWidth = 1;
    const vl = (x, col) => { const p = Math.round(X(x)) + 0.5; ctx.strokeStyle = col; ctx.beginPath(); ctx.moveTo(p, box.y); ctx.lineTo(p, box.y + box.h); ctx.stroke(); };
    const hl = (y, col) => { const p = Math.round(Y(y)) + 0.5; ctx.strokeStyle = col; ctx.beginPath(); ctx.moveTo(box.x, p); ctx.lineTo(box.x + box.w, p); ctx.stroke(); };
    xt.minor.forEach(x => vl(x, P.grid)); yminor.forEach(y => hl(y, P.grid));
    xt.major.forEach(x => vl(x, P.grid2)); yt.major.forEach(y => hl(y, P.grid2));
    if (!o.logx && x0 < 0 && x1 > 0) vl(0, P.axis);
    if (y0 < 0 && y1 > 0) hl(0, P.axis);
    ctx.restore();
    ctx.strokeStyle = P.grid2; ctx.lineWidth = 1; ctx.strokeRect(box.x + 0.5, box.y + 0.5, box.w - 1, box.h - 1);
    ctx.fillStyle = P.muted; ctx.font = `${fs}px ${FONT}`;
    if (!o.noXLabels) {
      ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      let lastR = -1e9;
      xt.major.forEach(x => {
        const lab = o.logx ? logLabel(x) : tickLabel(x, xt.step), px = X(x), w = ctx.measureText(lab).width;
        if (px - w / 2 < lastR + 8 || px < box.x - 2 || px > box.x + box.w + 2) return;
        ctx.fillText(lab, px, box.y + box.h + 4); lastR = px + w / 2;
      });
    }
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    yt.major.forEach(y => { const py = Y(y); if (py >= box.y - 2 && py <= box.y + box.h + 2) ctx.fillText(tickLabel(y, yt.step), box.x - 5, py); });
    if (o.xlabel) { ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillText(o.xlabel, box.x + box.w / 2, box.y + box.h + fs + 9); }
    if (o.ylabel) { ctx.save(); ctx.translate(o.ylx ?? 12, box.y + box.h / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.ylabel, 0, 0); ctx.restore(); }
    return ax;
  }
  function line(ctx, ax, pts, s) {
    ctx.save(); clip(ctx, ax.box);
    ctx.strokeStyle = s.color; ctx.lineWidth = s.w || 2; ctx.setLineDash(s.dash || []); ctx.globalAlpha = s.alpha ?? 1; ctx.lineJoin = 'round'; ctx.lineCap = 'round';
    ctx.beginPath();
    let pen = false;
    for (const p of pts) {
      const x = ax.X(p[0]), y = ax.Y(p[1]);
      if (!Number.isFinite(x) || !Number.isFinite(y) || Math.abs(x) > 1e7 || Math.abs(y) > 1e7) { pen = false; continue; }
      if (pen) ctx.lineTo(x, y); else { ctx.moveTo(x, y); pen = true; }
    }
    ctx.stroke(); ctx.restore();
  }
  function arrowsAlong(ctx, ax, pts, n, color, size = 9) {
    const px = [];
    for (const p of pts) { const x = ax.X(p[0]), y = ax.Y(p[1]); if (Number.isFinite(x) && Number.isFinite(y) && Math.abs(x) < 1e6 && Math.abs(y) < 1e6) px.push([x, y]); }
    if (px.length < 3) return;
    const cum = [0];
    for (let i = 1; i < px.length; i++) cum.push(cum[i - 1] + Math.hypot(px[i][0] - px[i - 1][0], px[i][1] - px[i - 1][1]));
    const tot = cum[cum.length - 1];
    if (tot < 24) return;
    ctx.save(); clip(ctx, ax.box); ctx.fillStyle = color;
    for (let k = 1; k <= n; k++) {
      const target = tot * k / (n + 1);
      let i = cum.findIndex(c => c >= target); if (i < 1) i = 1;
      let j = i - 1; while (j > 0 && cum[i] - cum[j] < 6) j--;
      const a = Math.atan2(px[i][1] - px[j][1], px[i][0] - px[j][0]), [xb, yb] = px[i];
      ctx.beginPath();
      ctx.moveTo(xb + Math.cos(a) * size * 0.6, yb + Math.sin(a) * size * 0.6);
      ctx.lineTo(xb + Math.cos(a + 2.6) * size, yb + Math.sin(a + 2.6) * size);
      ctx.lineTo(xb + Math.cos(a - 2.6) * size, yb + Math.sin(a - 2.6) * size);
      ctx.closePath(); ctx.fill();
    }
    ctx.restore();
  }
  function xMark(ctx, x, y, col, r = 7) {
    ctx.save(); ctx.lineCap = 'round';
    for (const [c, w] of [[P.bg, 6.5], [col, 3]]) { ctx.strokeStyle = c; ctx.lineWidth = w; ctx.beginPath(); ctx.moveTo(x - r, y - r); ctx.lineTo(x + r, y + r); ctx.moveTo(x + r, y - r); ctx.lineTo(x - r, y + r); ctx.stroke(); }
    ctx.restore();
  }
  function dot(ctx, x, y, col, r = 5, hollow = false) {
    if (!Number.isFinite(x) || !Number.isFinite(y)) return;
    ctx.save(); ctx.beginPath(); ctx.arc(x, y, r, 0, 2 * Math.PI);
    ctx.lineWidth = hollow ? 2.5 : 2; ctx.strokeStyle = hollow ? col : P.bg; ctx.fillStyle = hollow ? P.bg : col;
    ctx.fill(); ctx.stroke(); ctx.restore();
  }
  function text(ctx, s, x, y, o = {}) {
    ctx.save();
    ctx.font = o.font || `${o.size || 12}px ${FONT}`; ctx.textAlign = o.align || 'left'; ctx.textBaseline = o.base || 'middle';
    ctx.lineJoin = 'round'; ctx.strokeStyle = P.bg; ctx.lineWidth = 4; ctx.strokeText(s, x, y);
    ctx.fillStyle = o.color || P.ink; ctx.fillText(s, x, y); ctx.restore();
  }
  function vmark(ctx, ax, xv, col, dash = [], w = 1.2) {
    const px = ax.X(xv); if (px < ax.box.x || px > ax.box.x + ax.box.w) return;
    ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = w; ctx.setLineDash(dash); ctx.beginPath(); ctx.moveTo(px, ax.box.y); ctx.lineTo(px, ax.box.y + ax.box.h); ctx.stroke(); ctx.restore();
  }
  function hmark(ctx, ax, yv, col, dash = [], w = 1.2) {
    const py = ax.Y(yv); if (py < ax.box.y || py > ax.box.y + ax.box.h) return;
    ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = w; ctx.setLineDash(dash); ctx.beginPath(); ctx.moveTo(ax.box.x, py); ctx.lineTo(ax.box.x + ax.box.w, py); ctx.stroke(); ctx.restore();
  }
  function darrow(ctx, x, ya, yb, col) {
    if (Math.abs(yb - ya) < 6) return;
    ctx.save(); ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(x, ya); ctx.lineTo(x, yb); ctx.stroke();
    for (const [y, d] of [[ya, Math.sign(ya - yb)], [yb, Math.sign(yb - ya)]]) { ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x - 5, y - 9 * d); ctx.lineTo(x + 5, y - 9 * d); ctx.closePath(); ctx.fill(); }
    ctx.restore();
  }
  function circle(ctx, ax, r, col, dash) {
    const pr = r * ax.box.w / (ax.x1 - ax.x0);
    ctx.save(); clip(ctx, ax.box); ctx.strokeStyle = col; ctx.lineWidth = 1; ctx.setLineDash(dash);
    ctx.beginPath(); ctx.arc(ax.X(0), ax.Y(0), pr, 0, 2 * Math.PI); ctx.stroke(); ctx.restore();
  }
  function centreMsg(ctx, W, H, lines, col) {
    lines.forEach((t, i) => text(ctx, t, W / 2, H / 2 + (i - (lines.length - 1) / 2) * 24, { align: 'center', size: 15, color: col || P.muted }));
  }

  // ---------------- Nyquist drawing ----------------
  function squeeze(z, R0) {
    const r = Math.hypot(z.re, z.im);
    if (!Number.isFinite(r)) return [NaN, NaN];
    if (r <= R0) return [z.re, z.im];
    const f = R0 * (2 - R0 / r) / r;
    return [z.re * f, z.im * f];
  }
  function mapped(res, sq) {
    const key = sq ? 'sq' : 'raw';
    res._m = res._m || {};
    if (!res._m[key]) res._m[key] = res.contour.map(pc => ({ kind: pc.kind, pts: pc.L.map(z => (sq ? squeeze(z, res.R0) : [z.re, z.im])) }));
    return res._m[key];
  }
  function autoView(m, extra = []) {
    let x0 = -1.25, x1 = 0.25, y0 = -0.35, y1 = 0.35;
    const up = p => { if (!Number.isFinite(p[0]) || !Number.isFinite(p[1])) return; x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); };
    m.forEach(pc => { if (pc.kind !== 'arc') pc.pts.forEach(up); });
    extra.forEach(up);
    const pad = 0.07 * Math.max(x1 - x0, y1 - y0);
    return { x0: x0 - pad, x1: x1 + pad, y0: y0 - pad, y1: y1 + pad };
  }
  function drawNyquist(ctx, box, res, o = {}) {
    const sq = o.squeeze !== false, m = mapped(res, sq), small = !!o.small;
    const ax = axes(ctx, box, o.view || autoView(m, o.extra || []), { equal: true, small, xlabel: small ? null : 'Re L(jω)', ylabel: small ? null : 'Im L(jω)', ylx: o.ylx });
    if (sq && res.hasFar) {
      circle(ctx, ax, res.R0, P.axis, [4, 4]);
      circle(ctx, ax, 2 * res.R0, P.axis, [1, 4]);
      if (!small) {
        text(ctx, `true scale inside |L| = ${fmt(res.R0)}`, ax.X(res.R0 * 0.72), ax.Y(res.R0 * 0.72), { color: P.muted, size: 11, base: 'bottom' });
        text(ctx, '|L| → ∞', ax.X(-1.45 * res.R0), ax.Y(-1.45 * res.R0), { color: P.muted, size: 11, align: 'right', base: 'top' });
      }
    }
    const lw = small ? 1.6 : 2.3, as = small ? 7 : 9;
    for (const pc of m) {
      if ((pc.kind === 'indent' || pc.kind === 'indent0') && o.arcs !== false) { line(ctx, ax, pc.pts, { color: P.red, w: lw * 0.85, dash: [2, 4] }); arrowsAlong(ctx, ax, pc.pts, 1, P.red, as); }
      if (pc.kind === 'neg' && o.neg !== false) { line(ctx, ax, pc.pts, { color: P.blue2, w: lw * 0.85, dash: [7, 5] }); arrowsAlong(ctx, ax, pc.pts, 2, P.blue2, as); }
    }
    for (const pc of m) if (pc.kind === 'pos') { line(ctx, ax, pc.pts, { color: P.blue, w: lw }); arrowsAlong(ctx, ax, pc.pts, 2, P.blue, as + 1); }
    xMark(ctx, ax.X(-1), ax.Y(0), P.red, small ? 5 : 7);
    if (!small) text(ctx, '−1 + j0', ax.X(-1) - 10, ax.Y(0) - 14, { color: P.red, align: 'right', font: `600 13px ${FONT}` });
    return ax;
  }
  function panZoom(f) {
    const ptrs = new Map();
    let pinch = null;
    const rel = e => { const r = f.cv.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
    const cur = () => (f.view ? { ...f.view } : { x0: f.ax.x0, x1: f.ax.x1, y0: f.ax.y0, y1: f.ax.y1 });
    const zoomAt = (px, py, k) => { if (!f.ax) return; const x = f.ax.invX(px), y = f.ax.invY(py), v = cur(); f.view = { x0: x + (v.x0 - x) * k, x1: x + (v.x1 - x) * k, y0: y + (v.y0 - y) * k, y1: y + (v.y1 - y) * k }; f.draw(); };
    const hint = document.createElement('div');
    hint.className = 'zhint'; hint.textContent = 'Hold Ctrl and scroll to zoom';
    f.el.appendChild(hint);
    let hintT = 0;
    f.cv.addEventListener('wheel', e => {
      if (!f.ax) return;
      if (!e.ctrlKey && !e.metaKey) { hint.classList.add('on'); clearTimeout(hintT); hintT = setTimeout(() => hint.classList.remove('on'), 1100); return; }
      e.preventDefault();
      const [px, py] = rel(e);
      zoomAt(px, py, Math.exp(Math.max(-0.6, Math.min(0.6, e.deltaY * (e.deltaMode ? 0.05 : 0.0025)))));
    }, { passive: false });
    f.cv.addEventListener('pointerdown', e => { if (e.pointerType === 'mouse' && f.cv.setPointerCapture) f.cv.setPointerCapture(e.pointerId); ptrs.set(e.pointerId, rel(e)); f.moved = 0; });
    f.cv.addEventListener('pointermove', e => {
      if (!ptrs.has(e.pointerId) || !f.ax) return;
      const p = rel(e), prev = ptrs.get(e.pointerId);
      ptrs.set(e.pointerId, p);
      if (ptrs.size === 1) {
        if (e.pointerType === 'touch') return; // one finger scrolls the page

        const dx = p[0] - prev[0], dy = p[1] - prev[1];
        f.moved += Math.abs(dx) + Math.abs(dy);
        if (f.moved < 4) return;
        const v = cur(), sx = (v.x1 - v.x0) / f.ax.box.w, sy = (v.y1 - v.y0) / f.ax.box.h;
        f.view = { x0: v.x0 - dx * sx, x1: v.x1 - dx * sx, y0: v.y0 + dy * sy, y1: v.y1 + dy * sy };
        f.draw();
      } else if (ptrs.size === 2) {
        const [a, b] = [...ptrs.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        if (pinch) zoomAt((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, pinch / d);
        pinch = d; f.moved = 99;
      }
    });
    const up = e => { ptrs.delete(e.pointerId); if (ptrs.size < 2) pinch = null; };
    f.cv.addEventListener('pointerup', up);
    f.cv.addEventListener('pointercancel', up);
    f.cv.addEventListener('dblclick', () => { f.view = null; f.draw(); });
  }

  // ---------------- state ----------------
  const st = { expr: '', K: 2, T: 0, S: null, res: null, bd: null, linear: true, note: '', w: 450, neg: true, arcs: true, sq: true, vec: true, ks: null, ksKey: '' };
  const store = {
    get() { try { return JSON.parse(localStorage.getItem('gcl.v1') || '{}'); } catch (e) { return {}; } },
    set(o) { try { localStorage.setItem('gcl.v1', JSON.stringify({ ...store.get(), ...o })); } catch (e) { /* storage unavailable */ } },
  };
  const readNum = (el, d) => { const v = parseFloat(el.value); return Number.isFinite(v) ? v : d; };
  const curW = () => { const b = st.bd.w, lo = lg(b[0]), hi = lg(b[b.length - 1]); return 10 ** (lo + (hi - lo) * st.w / 1000); };

  // ---------------- Nyquist view ----------------
  const nyqFig = Fig('#fig-nyq', (ctx, W, H, f) => {
    if (!st.res) return;
    const small = W < 520, L = small ? 46 : 60;
    const ax = drawNyquist(ctx, { x: L, y: 10, w: W - L - 12, h: H - 10 - (small ? 40 : 46) }, st.res, { view: f.view, neg: st.neg, arcs: st.arcs, squeeze: st.sq, ylx: 13 });
    f.ax = ax;
    if (f.view) f.view = { x0: ax.x0, x1: ax.x1, y0: ax.y0, y1: ax.y1 };
    const w = curW(), Lw = st.S.L(C(0, w)), z = st.sq ? squeeze(Lw, st.res.R0) : [Lw.re, Lw.im];
    if (st.vec) { line(ctx, ax, [[0, 0], z], { color: P.purple, w: 1.8 }); line(ctx, ax, [[-1, 0], z], { color: P.green, w: 1.8, dash: [5, 4] }); }
    dot(ctx, ax.X(z[0]), ax.Y(z[1]), P.purple, 6);
  });
  panZoom(nyqFig);
  function magRange(arr) {
    const s = arr.filter(Number.isFinite).sort((a, b) => a - b);
    if (!s.length) return [-20, 20];
    return [Math.max(s[Math.floor(s.length * 0.01)], -140) - 6, Math.min(s[Math.min(s.length - 1, Math.floor(s.length * 0.99))], 140) + 6];
  }
  const bodeX = () => ({ x0: lg(st.bd.w[0]), x1: lg(st.bd.w[st.bd.w.length - 1]) });
  const magFig = Fig('#fig-mag', (ctx, W, H) => {
    if (!st.bd) return;
    const bd = st.bd, [lo, hi] = magRange(bd.mag);
    const ax = axes(ctx, { x: 42, y: 6, w: W - 50, h: H - 26 }, { ...bodeX(), y0: Math.min(lo, -6), y1: Math.max(hi, 6) }, { logx: true, small: true });
    line(ctx, ax, bd.w.map((w, i) => [lg(w), bd.mag[i]]), { color: P.blue, w: 1.8 });
    if (st.res.pm) dot(ctx, ax.X(lg(st.res.pm.w)), ax.Y(0), P.green, 4);
    const w = curW(), m = 20 * lg(Math.max(G.cabs(st.S.L(C(0, w))), 1e-300));
    vmark(ctx, ax, lg(w), P.purple, [], 1.4); dot(ctx, ax.X(lg(w)), ax.Y(m), P.purple, 4.5);
  });
  const phFig = Fig('#fig-ph', (ctx, W, H) => {
    if (!st.bd) return;
    const bd = st.bd, lo = Math.min(...bd.phase), hi = Math.max(...bd.phase);
    const ax = axes(ctx, { x: 42, y: 6, w: W - 50, h: H - 26 }, { ...bodeX(), y0: lo - 15, y1: hi + 15 }, { logx: true, small: true });
    for (let k = -4; k <= 2; k++) hmark(ctx, ax, -180 + 360 * k, P.red, [4, 3], 1);
    line(ctx, ax, bd.w.map((w, i) => [lg(w), bd.phase[i]]), { color: P.blue, w: 1.8 });
    if (st.res.gm) { const p = G.phaseAt(bd, st.res.gm.w); dot(ctx, ax.X(lg(st.res.gm.w)), ax.Y(p), P.red, 4); }
    const w = curW();
    vmark(ctx, ax, lg(w), P.purple, [], 1.4); dot(ctx, ax.X(lg(w)), ax.Y(G.phaseAt(bd, w)), P.purple, 4.5);
  });
  function updateReadout() {
    if (!st.S) return;
    const w = curW(), L = st.S.L(C(0, w)), mag = 20 * lg(Math.max(G.cabs(L), 1e-300));
    $('#readout').textContent = `ω = ${fmt(w)} rad/s · L(jω) = ${fmt(L.re)} ${L.im >= 0 ? '+' : '−'} j${fmt(Math.abs(L.im))} · |L| = ${fmt(G.cabs(L))} (${fmt(mag)} dB) · ∠L = ${fmt(G.phaseAt(st.bd, w))}° · |1 + L| = ${fmt(Math.hypot(1 + L.re, L.im))}`;
  }
  function updateStamp() {
    const r = st.res, el = $('#stamp');
    const v = r.marginal ? ['warn', 'MARGINAL'] : r.Z === 0 ? ['good', 'STABLE'] : ['bad', 'UNSTABLE'];
    el.className = `stamp ${v[0]}`;
    el.textContent = `P = ${r.P}   N = ${sgnN(r.N)}   Z = P + N = ${r.Z}\n${v[1]}`;
    el.style.whiteSpace = 'pre';
  }
  function solution() {
    const S = st.S, r = st.res, ep = G.endpoints(S), h = [];
    const p = (t, c = '') => h.push(`<p${c ? ` class="${c}"` : ''}>${esc(t)}</p>`);
    const H = t => h.push(`<h3>${esc(t)}</h3>`);
    const v = r.marginal ? ['warn', 'Marginally stable'] : r.Z === 0 ? ['good', 'Closed loop is stable'] : ['bad', `Closed loop is unstable: ${r.Z} pole${r.Z > 1 ? 's' : ''} in the RHP`];
    h.push(`<h2 class="${v[0]}">${esc(v[1])}</h2>`);
    if (st.note) p(st.note, 'note');
    H('Step 1 · Open-loop transfer function');
    p(`L(s) = ${S.exprStr()}`, 'm');
    p(`Poles: ${G.rootsStr(S.poles)}`, 'm');
    p(`Zeros: ${G.rootsStr(S.zeros)}`, 'm');
    p(`Type ${S.type} · n = ${S.n} poles, m = ${S.m} zeros, n − m = ${S.rel}`);
    if (S.cancelled.length) p(`Pole-zero cancellation at s = ${G.rootsStr(S.cancelled)}. A cancelled RHP pole is a hidden unstable mode.`, 'warn');
    H('Step 2 · P = open-loop poles in the RHP');
    p(`P = ${S.P}` + (S.P ? `   (at s = ${G.rootsStr(S.rhpPoles)})` : ''), 'key');
    if (S.n0p || S.axisW.length) {
      p('Poles on the jω-axis are bypassed by tiny semicircles to the right, so they are not counted in P. Each makes an infinite-radius arc:');
      if (S.n0p) p(`• ${S.n0p} pole${S.n0p > 1 ? 's' : ''} at s = 0 → ∞-arc of ${180 * S.n0p}°, clockwise (ω: 0⁻ → 0⁺)`);
      S.axisW.forEach((w, i) => p(`• pole${S.axisOrder[i] > 1 ? 's' : ''} at s = ±j${fmt(w)} → ∞-arc of ${180 * S.axisOrder[i]}°, clockwise, at ω = ±${fmt(w)}`));
    }
    H('Step 3 · Key points of the polar plot (ω: 0⁺ → ∞)');
    p(`ω → 0⁺: ${ep.start}`);
    if (r.asym != null) p(`Low-frequency asymptote: Re L → ${fmt(r.asym)}`);
    p(`ω → ∞: ${ep.end}`);
    if (r.realX.length) { p('Real-axis crossings (Im L = 0):'); r.realX.slice(0, 6).forEach(c => p(`ω = ${fmt(c.w)} rad/s  →  L = ${fmt(c.L.re)}`, 'm')); if (r.realX.length > 6) p(`… and ${r.realX.length - 6} more (spiral)`, 'note'); }
    else p('Real-axis crossings: none for ω > 0');
    if (r.imagX.length) { p('Imaginary-axis crossings (Re L = 0):'); r.imagX.slice(0, 4).forEach(c => p(`ω = ${fmt(c.w)} rad/s  →  L = j(${fmt(c.L.im)})`, 'm')); }
    p('The ω < 0 half is the mirror image about the real axis.', 'note');
    H('Step 4 · Encirclements of −1 + j0');
    if (r.marginal) p('The plot passes through −1 + j0, so N is undefined.', 'bad');
    else { p(`N = ${sgnN(r.N)}   ` + (r.N ? `(${Math.abs(r.N)} net ${r.N > 0 ? 'clockwise' : 'counter-clockwise'})` : '(no net encirclement)'), 'key'); p('Clockwise = +1, counter-clockwise = −1.', 'note'); }
    H('Step 5 · Nyquist criterion Z = P + N');
    if (r.marginal) p('Marginally stable: closed-loop poles on the jω-axis (sustained oscillation).', 'bad');
    else { p(`Z = ${S.P} + (${r.N}) = ${r.Z}`, 'key'); p(r.Z === 0 ? 'Closed loop is STABLE ✔' : `Closed loop is UNSTABLE ✘ (${r.Z} RHP pole${r.Z > 1 ? 's' : ''})`, r.Z === 0 ? 'good' : 'bad'); }
    if (r.char) {
      p(`Check: 1 + G(s)H(s) = 0  ⇒  ${G.polyStr(r.char)} = 0`, 'm');
      p(`Closed-loop poles: ${G.rootsStr(r.clPoles)}`, 'm');
      const ok = r.marginal || r.Zpoly === r.Z;
      p(`RHP roots = ${r.Zpoly}  ${ok ? '✔ agrees with Nyquist' : '✘ differs'}`, ok ? 'good' : 'bad');
    } else p('With a delay there are infinitely many closed-loop poles, so Routh cannot be used. Nyquist still works — a favourite GATE twist.', 'note');
    H('Step 6 · Relative stability');
    if (r.gm) {
      p(`Phase crossover ω_pc = ${fmt(r.gm.w)} rad/s, L(jω_pc) = ${fmt(r.gm.L.re)}`);
      p(`GM = 1/${fmt(Math.abs(r.gm.L.re))} = ${fmt(r.gm.gm)} = ${fmt(r.gm.gmDb)} dB`, 'key');
      if (st.linear) p(`The plot reaches −1 if the gain is multiplied by ${fmt(r.gm.gm)} (K → ${fmt(st.K * r.gm.gm)}).`);
    } else p('No phase crossover (never cuts the negative real axis) ⇒ GM = ∞', 'key');
    if (r.pm) { p(`Gain crossover ω_gc = ${fmt(r.pm.w)} rad/s (|L| = 1)`); p(`PM = 180° + ∠L(jω_gc) = ${fmt(r.pm.pm)}°`, 'key'); }
    else p('|L(jω)| never equals 1 ⇒ PM undefined (∞)', 'key');
    p(S.minPhase ? 'Minimum phase and open-loop stable: GM > 0 dB and PM > 0° ⇔ stable.' : 'Open-loop unstable, non-minimum phase or delayed: decide stability with Z = P + N, not with the signs of GM and PM.', S.minPhase ? 'note' : 'warn');
    $('#sol-nyq').innerHTML = h.join('');
  }

  // ---------------- Bode view ----------------
  const bodeFig = Fig('#fig-bode', (ctx, W, H) => {
    if (!st.bd) return;
    const bd = st.bd, r = st.res, small = W < 520, L = small ? 50 : 64, gap = 30, top = 8, bot = 40;
    const hm = Math.round((H - top - bot - gap) * 0.56), hp = H - top - bot - gap - hm;
    const bm = { x: L, y: top, w: W - L - 12, h: hm }, bp = { x: L, y: top + hm + gap, w: W - L - 12, h: hp };
    const asymOn = $('#b-asym').checked, margOn = $('#b-marg').checked, cornOn = $('#b-corn').checked;
    const [lo, hi] = magRange(asymOn ? bd.mag.concat(bd.asym) : bd.mag);
    const axm = axes(ctx, bm, { ...bodeX(), y0: Math.min(lo, -10), y1: Math.max(hi, 10) }, { logx: true, ylabel: 'Magnitude (dB)', ylx: 13 });
    const plo = Math.min(...bd.phase), phi = Math.max(...bd.phase);
    const axp = axes(ctx, bp, { ...bodeX(), y0: plo - 15, y1: phi + 15 }, { logx: true, ylabel: 'Phase (deg)', ylx: 13, xlabel: 'ω (rad/s), log scale' });
    for (let k = -5; k <= 2; k++) { const ref = -180 + 360 * k; if (ref > plo - 15 && ref < phi + 15) { hmark(ctx, axp, ref, P.red, [5, 4], 1); text(ctx, `${ref}°`.replace('-', '−'), bp.x + 6, axp.Y(ref) - 9, { color: P.red, size: 11 }); } }
    if (cornOn) {
      let last = -1e9;
      bd.corners.forEach(c => {
        vmark(ctx, axm, lg(c.w), P.axis, [2, 3], 1); vmark(ctx, axp, lg(c.w), P.axis, [2, 3], 1);
        const px = axm.X(lg(c.w));
        if (px - last > 54) { text(ctx, `ω = ${fmt(c.w, 3)}`, px + 4, bm.y + 12, { color: P.muted, size: 11 }); last = px; }
      });
    }
    if (asymOn) line(ctx, axm, bd.w.map((w, i) => [lg(w), bd.asym[i]]), { color: P.amber, w: 2, dash: [7, 5] });
    line(ctx, axm, bd.w.map((w, i) => [lg(w), bd.mag[i]]), { color: P.blue, w: 2.3 });
    line(ctx, axp, bd.w.map((w, i) => [lg(w), bd.phase[i]]), { color: P.blue, w: 2.3 });
    if (margOn) {
      if (r.pm) {
        const wg = r.pm.w, ph = G.phaseAt(bd, wg), ref = ph - r.pm.pm;
        vmark(ctx, axm, lg(wg), P.green, [6, 3, 1, 3], 1.4); vmark(ctx, axp, lg(wg), P.green, [6, 3, 1, 3], 1.4);
        darrow(ctx, axp.X(lg(wg)), axp.Y(ref), axp.Y(ph), P.green);
        text(ctx, `PM = ${fmt(r.pm.pm)}°`, axp.X(lg(wg)) + 9, (axp.Y(ref) + axp.Y(ph)) / 2, { color: P.green, font: `600 13px ${FONT}` });
        text(ctx, `ω_gc = ${fmt(wg)}`, axm.X(lg(wg)) + 6, axm.Y(0) - 12, { color: P.green, size: 12 });
      }
      if (r.gm) {
        const wp = r.gm.w, mg = 20 * lg(G.cabs(r.gm.L));
        vmark(ctx, axm, lg(wp), P.red, [6, 3, 1, 3], 1.4); vmark(ctx, axp, lg(wp), P.red, [6, 3, 1, 3], 1.4);
        darrow(ctx, axm.X(lg(wp)), axm.Y(mg), axm.Y(0), P.red);
        text(ctx, `GM = ${fmt(r.gm.gmDb)} dB`, axm.X(lg(wp)) + 9, (axm.Y(mg) + axm.Y(0)) / 2 + 14, { color: P.red, font: `600 13px ${FONT}` });
        text(ctx, `ω_pc = ${fmt(wp)}`, axp.X(lg(wp)) + 6, bp.y + bp.h - 12, { color: P.red, size: 12 });
      }
    }
    const w = curW();
    vmark(ctx, axm, lg(w), P.purple, [], 1.2); vmark(ctx, axp, lg(w), P.purple, [], 1.2);
    // legend bottom-left: the magnitude falls with ω, so that corner is usually empty
    const lx = bm.x + 10;
    ctx.save(); ctx.font = `12px ${FONT}`; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    const items = [[P.blue, [], 'exact'], ...(asymOn ? [[P.amber, [7, 5], 'straight-line']] : []), [P.purple, [], 'ω cursor']];
    items.forEach(([c, d, t], i) => {
      const y = bm.y + bm.h - 14 - (items.length - 1 - i) * 18;
      ctx.strokeStyle = c; ctx.lineWidth = 2.2; ctx.setLineDash(d); ctx.beginPath(); ctx.moveTo(lx, y); ctx.lineTo(lx + 28, y); ctx.stroke(); ctx.setLineDash([]);
      ctx.lineWidth = 4; ctx.strokeStyle = P.bg; ctx.strokeText(t, lx + 34, y); ctx.fillStyle = P.ink; ctx.fillText(t, lx + 34, y);
    });
    ctx.restore();
  });
  function bodeAside() {
    const S = st.S, r = st.res, bd = st.bd, h = [];
    const kdb = 20 * lg(Math.abs(S.kdc));
    h.push('<h2>Reading this Bode plot</h2><h3>Asymptotic magnitude</h3>');
    h.push(`<p>Bode gain K = lim s<sup>type</sup>·L(s) = <span class="m">${esc(fmt(S.kdc))}</span>, so 20 log|K| = <span class="m">${esc(fmt(kdb))} dB</span>.</p>`);
    h.push(`<p>Initial slope −20 × type = <span class="m">${esc(fmt(-20 * S.type))} dB/dec</span>${S.type ? `; the initial line passes through ${esc(fmt(kdb))} dB at ω = 1` : ''}.</p>`);
    h.push(`<p>Final slope −20 × (n − m) = <span class="m">${esc(fmt(-20 * S.rel))} dB/dec</span>.</p>`);
    h.push('<h3>Corner frequencies</h3>');
    if (bd.corners.length) {
      h.push('<div class="scroll"><table><thead><tr><th>ω (rad/s)</th><th>Factor</th><th>Slope change</th></tr></thead><tbody>' +
        bd.corners.map(c => `<tr><td class="n">${esc(fmt(c.w))}</td><td>${esc(c.kind)}${c.zeta != null ? ` (ζ = ${esc(fmt(c.zeta, 3))})` : ''}</td><td class="n">${esc((c.order > 0 ? '+' : '−') + Math.abs(20 * c.order))} dB/dec</td></tr>`).join('') + '</tbody></table></div>');
      if (bd.corners.some(c => c.zeta != null && c.zeta < 0.707)) h.push('<p class="note">ζ &lt; 0.707: a resonant peak rises above the straight line.</p>');
    } else h.push('<p>None — no finite non-zero poles or zeros.</p>');
    h.push('<h3>Margins</h3>');
    h.push(r.pm ? `<p>ω_gc = <span class="m">${esc(fmt(r.pm.w))}</span> rad/s, where |L| crosses 0 dB.</p><p class="key">PM = ${esc(fmt(r.pm.pm))}° (phase above −180° at ω_gc)</p>` : '<p class="key">|L| never crosses 0 dB ⇒ PM = ∞</p>');
    h.push(r.gm ? `<p>ω_pc = <span class="m">${esc(fmt(r.gm.w))}</span> rad/s, where the phase crosses −180°.</p><p class="key">GM = −20 log|L(jω_pc)| = ${esc(fmt(r.gm.gmDb))} dB</p>` : '<p class="key">Phase never crosses −180° ⇒ GM = ∞</p>');
    if (r.pm && r.gm) { const ok = r.pm.w < r.gm.w; h.push(`<p class="${ok ? 'good' : 'bad'}">ω_gc ${ok ? '&lt;' : '&gt;'} ω_pc ⇒ ${ok ? 'stable' : 'unstable'} (minimum-phase rule)</p>`); }
    if (S.T) h.push(`<p class="warn">Delay e<sup>−${esc(fmt(S.T))}s</sup> leaves the magnitude alone but subtracts 57.3·ωT degrees of phase — it eats the phase margin.</p>`);
    if (!S.minPhase) h.push('<p class="warn">Not minimum phase or open-loop unstable: the margins alone can mislead, so confirm with Z = P + N on the Nyquist tab.</p>');
    h.push('<h3>Same facts on both plots</h3><div class="scroll"><table><thead><tr><th>Nyquist plot</th><th>Bode plot</th></tr></thead><tbody>' +
      [['|L| = 1 circle', '0 dB line'], ['negative real axis', '−180° line'], ['distance from −1 to the crossing', 'GM in dB'], ['angle from the negative real axis at |L| = 1', 'PM']]
        .map(([a, b]) => `<tr><td>${a}</td><td>${b}</td></tr>`).join('') + '</tbody></table></div>');
    $('#sol-bode').innerHTML = h.join('');
  }

  // ---------------- range of K ----------------
  const zAt = (ks, K) => { let i = ks.Ks.findIndex(k => k >= K); if (i < 0) i = ks.Ks.length - 1; return ks.Z[i]; };
  const zFig = Fig('#fig-z', (ctx, W, H) => {
    const ks = st.ks;
    if (!ks) return;
    if (!ks.ok) { centreMsg(ctx, W, H, ['This sweep is not available for this expression.']); return; }
    const top = Math.max(2, Math.max(...ks.Z) + 0.6), small = W < 520;
    const ax = axes(ctx, { x: 44, y: 8, w: W - 56, h: H - 50 }, { x0: lg(ks.Ks[0]), x1: lg(ks.Ks[ks.Ks.length - 1]), y0: -0.25, y1: top }, { logx: true, xlabel: 'K (log scale)', small });
    ctx.save(); clip(ctx, ax.box); ctx.fillStyle = P.green; ctx.globalAlpha = 0.14;
    for (let i = 0; i < ks.Ks.length - 1; i++) if (ks.Z[i] === 0) { const a = ax.X(lg(ks.Ks[i])), b = ax.X(lg(ks.Ks[i + 1])); ctx.fillRect(a, ax.box.y, b - a + 0.6, ax.box.h); }
    ctx.restore();
    const pts = [];
    ks.Ks.forEach((k, i) => { pts.push([lg(k), ks.Z[i]]); if (i + 1 < ks.Ks.length) pts.push([lg(ks.Ks[i + 1]), ks.Z[i]]); });
    line(ctx, ax, pts, { color: P.ink, w: 2.2 });
    let last = -1e9;
    ks.crit.slice(0, 10).forEach(c => {
      vmark(ctx, ax, lg(c), P.red, [2, 3], 1.2);
      const px = ax.X(lg(c));
      if (px - last > 46) { text(ctx, fmt(c), px + 4, ax.box.y + 12, { color: P.red, size: 12 }); last = px; }
    });
    if (st.K > 0) { vmark(ctx, ax, lg(st.K), P.purple, [6, 4], 1.8); text(ctx, `K = ${fmt(st.K)}`, ax.X(lg(st.K)) + 5, ax.box.y + ax.box.h - 12, { color: P.purple, font: `600 12px ${FONT}` }); }
  });
  const l1Fig = Fig('#fig-l1', (ctx, W, H) => {
    const ks = st.ks;
    if (!ks) return;
    if (!ks.ok || !ks.linear || !ks.baseRes) { centreMsg(ctx, W, H, ['K enters the expression non-linearly,', 'so the −1/K picture does not apply.', 'The Z(K) curve above is still exact.']); return; }
    const br = ks.baseRes, small = W < 520, L = small ? 46 : 60;
    const ax = drawNyquist(ctx, { x: L, y: 10, w: W - L - 12, h: H - 10 - (small ? 40 : 46) }, br, { ylx: 13 });
    ks.crit.slice(0, 8).forEach(c => { const q = squeeze(C(-1 / c, 0), br.R0); dot(ctx, ax.X(q[0]), ax.Y(0), P.ink, 3.5); });
    if (st.K > 0) {
      const q = squeeze(C(-1 / st.K, 0), br.R0);
      xMark(ctx, ax.X(q[0]), ax.Y(0), P.purple, 8);
      text(ctx, `−1/K = ${fmt(-1 / st.K)}`, ax.X(q[0]), ax.Y(0) + 24, { color: P.purple, align: 'center', font: `600 13px ${FONT}` });
    }
  });
  function gainUpdate(force) {
    const kmin = readNum($('#kmin'), 1e-3), kmax = readNum($('#kmax'), 1e4);
    if (!(kmin > 0 && kmax > kmin)) { $('#sol-gain').innerHTML = '<p class="bad">Need 0 &lt; “from” &lt; “to”.</p>'; return; }
    const key = `${st.expr}|${st.T}|${kmin}|${kmax}`;
    if (force || key !== st.ksKey) { st.ks = G.kSweep(st.expr, st.T, kmin, kmax); st.ksKey = key; }
    const ks = st.ks, h = ['<h2>Range of K</h2>'];
    if (!ks.ok) h.push(`<p class="bad">${esc(ks.msg)}</p>`);
    else {
      if (ks.intervals.length) ks.intervals.forEach(iv => h.push(`<p class="good">Stable for ${esc(G.intervalStr(iv, ks.kmin, ks.kmax))}</p>`));
      else h.push(`<p class="bad">Unstable for every K in [${esc(fmt(ks.kmin))}, ${esc(fmt(ks.kmax))}]</p>`);
      if (ks.crit.length) h.push(`<p>Critical gains: <span class="m">${esc(ks.crit.slice(0, 8).map(c => fmt(c)).join(', '))}${ks.crit.length > 8 ? ' …' : ''}</span></p>`);
      const zc = zAt(ks, st.K);
      h.push(`<p class="${zc === 0 ? 'good' : 'bad'}">Current K = ${esc(fmt(st.K))} → Z = ${esc(fmt(zc))}</p>`);
      h.push(`<p class="note">Method: ${esc(ks.method)}</p>`);
    }
    h.push('<h3>Why the −1/K trick works</h3><p class="m">1 + K·L₁(s) = 0  ⟺  L₁(s) = −1/K</p><p>Keep the K = 1 plot L₁(jω) fixed and slide the critical point −1/K along the negative real axis. Each negative-real-axis crossing x of L₁ gives a critical gain K = −1/x; between those gains the encirclement count, and so Z, cannot change.</p>');
    if (ks.ok && ks.linear && ks.baseRes) {
      const xs = ks.baseRes.realX.filter(c => c.L.re < 0).slice(0, 5).map(c => c.L.re);
      if (xs.length) h.push(`<p>Here L₁ crosses at <span class="m">${esc(xs.map(x => fmt(x)).join(', '))}</span> ⇒ K = <span class="m">${esc(xs.map(x => fmt(-1 / x)).join(', '))}</span></p>`);
    }
    h.push('<p class="note">Move the K slider at the top and watch the purple ✕ and the purple line move.</p>');
    $('#sol-gain').innerHTML = h.join('');
    zFig.draw(); l1Fig.draw();
  }

  // ---------------- principle of the argument ----------------
  const arg = { data: null, override: null, label: '', i: -1, anim: 0 };
  const sFig = Fig('#fig-s', (ctx, W, H, f) => {
    const d = arg.data;
    if (!d) return;
    const pts = d.s.map(q => [q.re, q.im]).concat(d.zs.map(q => [q.re, q.im]), d.ps.map(q => [q.re, q.im]), [[0, 0]]);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    pts.forEach(([x, y]) => { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); });
    const pad = 0.1 * Math.max(x1 - x0, y1 - y0, 1);
    const ax = axes(ctx, { x: 40, y: 8, w: W - 50, h: H - 46 }, { x0: x0 - pad, x1: x1 + pad, y0: y0 - pad, y1: y1 + pad }, { equal: true, small: true, xlabel: 'σ' });
    f.ax = ax;
    const poly = d.s.map(q => [q.re, q.im]); poly.push(poly[0]);
    ctx.save(); clip(ctx, ax.box); ctx.fillStyle = P.purple; ctx.globalAlpha = 0.08; ctx.beginPath(); poly.forEach(([x, y], i) => (i ? ctx.lineTo(ax.X(x), ax.Y(y)) : ctx.moveTo(ax.X(x), ax.Y(y)))); ctx.fill(); ctx.restore();
    line(ctx, ax, poly, { color: P.purple, w: 2.2 });
    arrowsAlong(ctx, ax, poly, 3, P.purple, 10);
    if (arg.i >= 0) {
      const s0 = d.s[arg.i];
      d.zs.forEach(q => line(ctx, ax, [[q.re, q.im], [s0.re, s0.im]], { color: P.green, w: 1 }));
      d.ps.forEach(q => line(ctx, ax, [[q.re, q.im], [s0.re, s0.im]], { color: P.red, w: 1 }));
    }
    d.zs.forEach((q, k) => dot(ctx, ax.X(q.re), ax.Y(q.im), P.green, d.zin[k] ? 7 : 5.5, !d.zin[k]));
    d.ps.forEach((q, k) => xMark(ctx, ax.X(q.re), ax.Y(q.im), P.red, d.pin[k] ? 7 : 5));
    if (arg.i >= 0) { const s0 = d.s[arg.i]; dot(ctx, ax.X(s0.re), ax.Y(s0.im), P.ink, 5.5); }
    text(ctx, `Z inside = ${d.Zi}    P inside = ${d.Pi}`, ax.box.x + 8, ax.box.y + 14, { font: `600 13px ${FONT}` });
  });
  const fFig = Fig('#fig-f', (ctx, W, H) => {
    const d = arg.data;
    if (!d) return;
    const m = d.mF, closed = m.concat([m[0]]);
    let x0 = -0.3, x1 = 0.3, y0 = -0.3, y1 = 0.3;
    m.forEach(([x, y]) => { if (Number.isFinite(x) && Number.isFinite(y)) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); } });
    const pad = 0.08 * Math.max(x1 - x0, y1 - y0);
    const ax = axes(ctx, { x: 40, y: 8, w: W - 50, h: H - 46 }, { x0: x0 - pad, x1: x1 + pad, y0: y0 - pad, y1: y1 + pad }, { equal: true, small: true, xlabel: 'Re F' });
    line(ctx, ax, closed, { color: P.amber, w: 2.2 });
    arrowsAlong(ctx, ax, closed, 3, P.amber, 10);
    ctx.save(); ctx.strokeStyle = P.ink; ctx.lineWidth = 3; const ox = ax.X(0), oy = ax.Y(0);
    ctx.beginPath(); ctx.moveTo(ox - 8, oy); ctx.lineTo(ox + 8, oy); ctx.moveTo(ox, oy - 8); ctx.lineTo(ox, oy + 8); ctx.stroke(); ctx.restore();
    text(ctx, 'origin', ax.X(0) + 10, ax.Y(0) - 12, { size: 12, color: P.muted });
    if (arg.i >= 0) {
      line(ctx, ax, m.slice(0, arg.i + 1), { color: P.blue, w: 4, alpha: 0.55 });
      const z = m[arg.i];
      line(ctx, ax, [[0, 0], z], { color: P.ink, w: 1.6 });
      dot(ctx, ax.X(z[0]), ax.Y(z[1]), P.ink, 5.5);
      let acc = 0; for (let k = 0; k < arg.i; k++) if (Number.isFinite(d.dang[k])) acc += d.dang[k];
      const deg = -acc * 180 / Math.PI;
      text(ctx, `∠F has turned ${Math.round(deg)}° clockwise (${(deg / 360).toFixed(2)} turns)`, ax.box.x + 8, ax.box.y + ax.box.h - 14, { color: P.blue, font: `600 13px ${FONT}` });
    }
    text(ctx, `N = ${sgnN(d.N)} clockwise round the origin`, ax.box.x + 8, ax.box.y + 14, { font: `600 13px ${FONT}` });
  });
  function argCompute() {
    const txt = $('#fexpr').value;
    let tf;
    try {
      if (arg.override && txt === arg.label) tf = arg.override;
      else { arg.override = null; tf = G.parseTF(txt, 1).tf; }
    } catch (e) { $('#f-err').textContent = e.message; return; }
    $('#f-err').textContent = '';
    const shape = $('input[name=shape]:checked').value, cx = +$('#cx').value, cy = +$('#cy').value, r = +$('#cr').value, c = C(cx, cy);
    $('#cxo').textContent = fmt(cx); $('#cyo').textContent = fmt(cy); $('#cro').textContent = fmt(r);
    const zs = tf.num.length > 1 ? G.roots(tf.num) : [], ps = tf.den.length > 1 ? G.roots(tf.den) : [];
    const axisRoots = shape === 'D' ? [...zs, ...ps].filter(q => Math.abs(q.re) <= 1e-6 * Math.max(1, G.cabs(q)) && Math.abs(q.im) < 0.98 * r) : [];
    // the detour must be smaller than the gap to any other pole or zero (ideally it is infinitesimal)
    let dmin = Infinity;
    axisRoots.forEach(a => [...zs, ...ps].forEach(q => { const d = G.cabs(G.csub(q, a)); if (d > 1e-9) dmin = Math.min(dmin, d); }));
    const npts = Math.min(16000, Math.round(1600 * Math.max(1, r / 6)));
    const s = G.contourPoints(shape, c, r, npts, axisRoots.map(q => q.im), 0.4 * dmin);
    const F = s.map(q => G.cdiv(G.polyvalC(tf.num, q), G.polyvalC(tf.den, q)));
    const dang = F.map((v, i) => G.angDiff(v, F[(i + 1) % F.length]));
    let sum = 0; dang.forEach(v => { if (Number.isFinite(v)) sum += v; });
    const N = Math.round(-sum / (2 * Math.PI));
    const zin = zs.map(q => G.inside(shape, c, r, q)), pin = ps.map(q => G.inside(shape, c, r, q));
    const Zi = zin.filter(Boolean).length, Pi = pin.filter(Boolean).length;
    const mags = F.map(G.cabs).filter(Number.isFinite).sort((a, b) => a - b);
    const R0 = Math.max(1, 2 * (mags[Math.floor(mags.length * 0.6)] || 1));
    const sq = $('#f-sq').checked;
    const onC = [...zs, ...ps].filter(q => !axisRoots.includes(q)).some(q => s.some(p => G.cabs(G.csub(p, q)) < 0.02 * r));
    arg.data = { zs, ps, s, F, dang, N, zin, pin, Zi, Pi, mF: F.map(v => (sq ? squeeze(v, R0) : [v.re, v.im])) };
    if (arg.i >= s.length) arg.i = 0;
    const ok = N === Zi - Pi, h = [];
    h.push(`<h2 class="${ok ? 'good' : 'bad'}">N = Z − P: ${N} = ${Zi} − ${Pi} ${ok ? '✔' : '✘'}</h2>`);
    h.push(`<p>Zeros of F inside Γ: <span class="key">Z = ${Zi}</span>${Zi ? ` <span class="m">(${esc(G.rootsStr(zs.filter((_, k) => zin[k])))})</span>` : ''}</p>`);
    h.push(`<p>Poles of F inside Γ: <span class="key">P = ${Pi}</span>${Pi ? ` <span class="m">(${esc(G.rootsStr(ps.filter((_, k) => pin[k])))})</span>` : ''}</p>`);
    h.push(`<p>Clockwise encirclements of the origin by F(Γ): <span class="key">N = ${esc(sgnN(N))}</span></p>`);
    if (axisRoots.length) h.push(`<p class="note">Poles or zeros on the jω-axis (s = ${esc(G.rootsStr(axisRoots))}) are bypassed by small semicircles to the right, exactly as on the Nyquist tab, so they count as outside Γ.</p>`);
    if (onC) h.push('<p class="warn">A pole or zero sits almost on the contour — move the contour a little.</p>');
    if (shape === 'D' && [...zs, ...ps].some(q => q.re > 1e-6 * Math.max(1, G.cabs(q)) && G.cabs(q) >= r)) h.push('<p class="warn">Some right-half-plane poles or zeros of F lie beyond this radius. Increase the radius so the D-contour encloses the whole RHP.</p>');
    h.push('<h3>Why it works</h3><p>F(s) = k·Π(s − zᵢ)/Π(s − pⱼ), so ∠F = Σ∠(s − zᵢ) − Σ∠(s − pⱼ). As s goes once round Γ, the vector (s − q) makes a full turn only when q is inside. Press Animate and watch the thin lines: inside zeros add one clockwise turn each, inside poles take one away.</p>');
    h.push('<h3>The link to Nyquist</h3><p>Take F(s) = 1 + G(s)H(s) and the D-contour that encloses the whole right half-plane. Zeros of F are the closed-loop poles (Z) and poles of F are the open-loop poles (P). Encircling 0 by 1 + GH is encircling −1 by GH, so N = Z − P, which is Z = P + N.</p>');
    $('#sol-arg').innerHTML = h.join('');
    sFig.draw(); fFig.draw();
  }
  function argAnim() {
    if (!arg.anim) return;
    const n = arg.data.s.length;
    arg.i = (arg.i + Math.max(6, Math.round(n / 270))) % n;
    sFig.draw(); fFig.draw();
    arg.anim = requestAnimationFrame(argAnim);
  }

  // ---------------- practice ----------------
  const quiz = { q: null, sel: -1, done: false, sc: { c: 0, t: 0, s: 0 } };
  const scoreText = () => { const s = quiz.sc; $('#score').textContent = `Score ${s.c} / ${s.t}${s.t ? ` (${Math.round(100 * s.c / s.t)}%)` : ''} · streak ${s.s}`; };
  const qFig = Fig('#fig-q', (ctx, W, H) => {
    const q = quiz.q;
    if (!q) return;
    if (q.plot === 'polar4') {
      const gw = (W - 12) / 2, gh = (H - 12) / 2;
      q._sys.forEach((d, i) => {
        const bx = (i % 2) * (gw + 12), by = Math.floor(i / 2) * (gh + 12);
        const box = { x: bx + 34, y: by + 26, w: gw - 42, h: gh - 50 };
        drawNyquist(ctx, box, d.res, { small: true, neg: false, arcs: false });
        const right = quiz.done && i === q.answer;
        text(ctx, `(${'ABCD'[i]})${quiz.done ? '  ' + q.systems[i][0].replace(/\*/g, '·') : ''}`, bx + 34, by + 12, { font: `600 13px ${FONT}`, color: quiz.done ? (right ? P.green : P.muted) : P.ink });
      });
      return;
    }
    if (q.plot === 'nyquist' || (quiz.done && q._sys.length)) {
      const d = q._sys[0], small = W < 520, L = small ? 46 : 60;
      const ax = drawNyquist(ctx, { x: L, y: 10, w: W - L - 12, h: H - 10 - 46 }, d.res, { ylx: 13 });
      if (quiz.done) {
        const r = d.res;
        if (q.plot === 'nyquist') text(ctx, `P = ${r.P}, N = ${sgnN(r.N)} ⇒ Z = ${r.Z}`, ax.box.x + 10, ax.box.y + 16, { font: `600 14px ${FONT}`, color: r.Z === 0 ? P.green : P.red });
        else r.phaseX.slice(0, 2).forEach(c => { const z = squeeze(c.L, r.R0); dot(ctx, ax.X(z[0]), ax.Y(0), P.amber, 5.5); text(ctx, `crosses at ${fmt(c.L.re)}, ω_pc = ${fmt(c.w)}`, ax.X(z[0]) + 8, ax.Y(0) + 22, { color: P.amber, font: `600 12px ${FONT}` }); });
        if (q.plot !== 'nyquist') text(ctx, `G(s)H(s) = ${q.systems[0][0].replace(/\*/g, '·')}`, ax.box.x + 10, ax.box.y + 16, { font: `600 13px ${FONT}` });
      }
      return;
    }
    centreMsg(ctx, W, H, ['Solve it on paper first, as in the exam.', 'After you submit, the Nyquist plot', 'of this system appears here.']);
  });
  function newQuestion() {
    const q = G.makeQuestion($('#topic').value);
    q._sys = (q.systems || []).map(([e, K, T]) => { const S = G.fromExpr(e, K, T); return { S, res: G.nyquist(S) }; });
    quiz.q = q; quiz.sel = -1; quiz.done = false;
    $('#qtext').innerHTML = `<span class="qtag">${esc(q.topic)}</span>${esc(q.text)}`;
    $('#opts').innerHTML = q.options.map((o, i) => `<button type="button" class="opt" role="radio" aria-checked="false" data-i="${i}"><b>(${'abcd'[i]})</b><span>${esc(o)}</span></button>`).join('');
    $('#fb').textContent = '';
    $('#expl').textContent = '';
    $('#q-open').disabled = !q.load;
    qFig.draw();
  }
  function submit() {
    const q = quiz.q;
    if (!q || quiz.done) return;
    if (quiz.sel < 0) { $('#fb').textContent = 'Pick an option first.'; $('#fb').className = 'fb warn'; return; }
    quiz.done = true;
    const ok = quiz.sel === q.answer, sc = quiz.sc;
    sc.t++; if (ok) { sc.c++; sc.s++; } else sc.s = 0;
    $$('#opts .opt').forEach((b, i) => { if (i === q.answer) b.classList.add('right'); else if (i === quiz.sel) b.classList.add('wrong'); });
    $('#fb').textContent = ok ? '✔ Correct' : `✘ Not quite — the answer is (${'abcd'[q.answer]})`;
    $('#fb').className = `fb ${ok ? 'good' : 'bad'}`;
    $('#expl').textContent = q.explanation;
    scoreText(); store.set({ score: sc });
    qFig.draw();
  }

  // ---------------- analysis + inputs ----------------
  function analyze() {
    const expr = $('#expr').value, K = readNum($('#knum'), 1), T = readNum($('#tnum'), 0);
    let S, res, bd;
    try { S = G.fromExpr(expr, K, T); res = G.nyquist(S); bd = G.bode(S); }
    catch (e) { $('#err').textContent = e.message; return false; }
    $('#err').textContent = '';
    Object.assign(st, { expr, K, T, S, res, bd, linear: G.isLinearInK(expr) });
    if (K > 0) { const k = lg(K); if (k >= -2 && k <= 3) $('#kslide').value = k; }
    nyqFig.view = null;
    solution(); bodeAside(); updateStamp(); updateReadout();
    if (current === 'gain') gainUpdate(false);
    redrawAll();
    store.set({ expr, K, T, note: st.note });
    return true;
  }
  let pend = 0;
  const analyzeSoon = () => { if (!pend) pend = requestAnimationFrame(() => { pend = 0; analyze(); }); };
  function setInputs(expr, K, T, note) {
    $('#expr').value = expr; $('#knum').value = K; $('#tnum').value = T; st.note = note || '';
    analyze();
  }
  const presetSel = $('#preset');
  presetSel.innerHTML = '<option value="">Choose an example…</option>' + G.PRESETS.map((p, i) => `<option value="${i}">${esc(p[0])}</option>`).join('');
  presetSel.addEventListener('change', () => { if (presetSel.value === '') return; const p = G.PRESETS[+presetSel.value]; setInputs(p[1], p[2], p[3], p[4]); });
  $('#inputs').addEventListener('submit', e => { e.preventDefault(); analyze(); });
  $('#expr').addEventListener('input', () => { st.note = ''; presetSel.value = ''; });
  $('#knum').addEventListener('change', analyze);
  $('#tnum').addEventListener('change', analyze);
  $('#kslide').addEventListener('input', e => { $('#knum').value = Number((10 ** +e.target.value).toPrecision(3)); analyzeSoon(); });
  const cursorMoved = () => { updateReadout(); nyqFig.draw(); magFig.draw(); phFig.draw(); bodeFig.draw(); };
  $('#wslide').addEventListener('input', e => { st.w = +e.target.value; cursorMoved(); });
  let play = 0;
  const playStep = () => { st.w = (st.w + 3) % 1001; $('#wslide').value = st.w; cursorMoved(); play = requestAnimationFrame(playStep); };
  $('#play').addEventListener('click', () => {
    if (play) { cancelAnimationFrame(play); play = 0; $('#play').textContent = 'Animate ω'; }
    else { st.w = 0; $('#play').textContent = 'Stop'; play = requestAnimationFrame(playStep); }
  });
  [['#o-neg', 'neg'], ['#o-arcs', 'arcs'], ['#o-sq', 'sq'], ['#o-vec', 'vec']].forEach(([id, k]) => $(id).addEventListener('change', e => { st[k] = e.target.checked; if (k === 'sq') nyqFig.view = null; nyqFig.draw(); }));
  $('#zoom1').addEventListener('click', () => { nyqFig.view = { x0: -2.6, x1: 1.2, y0: -2, y1: 2 }; nyqFig.draw(); });
  $('#fit').addEventListener('click', () => { nyqFig.view = null; nyqFig.draw(); });
  ['#b-asym', '#b-marg', '#b-corn'].forEach(id => $(id).addEventListener('change', () => bodeFig.draw()));
  $('#ksweep').addEventListener('click', () => gainUpdate(true));
  ['#kmin', '#kmax'].forEach(id => $(id).addEventListener('change', () => gainUpdate(false)));

  ['#cx', '#cy', '#cr'].forEach(id => $(id).addEventListener('input', argCompute));
  $$('input[name=shape]').forEach(r => r.addEventListener('change', argCompute));
  $('#f-sq').addEventListener('change', argCompute);
  $('#f-draw').addEventListener('click', argCompute);
  $('#fexpr').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); argCompute(); } });
  $('#f-def').addEventListener('click', () => { $('#fexpr').value = '(s-1)(s^2+4s+5)/((s+1)(s-2)(s^2+2s+10))'; argCompute(); });
  $('#f-loop').addEventListener('click', () => {
    if (!st.S) return;
    if (st.T) { $('#f-err').textContent = 'With a delay, 1 + G(s)H(s) is not a ratio of polynomials. Set the delay to 0 on the Nyquist tab first.'; return; }
    const tf = st.S.tf;
    arg.override = { num: G.padd(tf.den, tf.num), den: tf.den };
    arg.label = `1 + G(s)H(s) from the Nyquist tab (K = ${fmt(st.K)})`;
    $('#fexpr').value = arg.label;
    $('input[name=shape][value=D]').checked = true;
    const big = Math.max(1, ...st.S.poles.map(G.cabs), ...st.S.zeros.map(G.cabs), ...(st.res.clPoles || []).map(G.cabs));
    const rr = Math.max(3, Math.ceil(1.3 * big));
    $('#cr').max = Math.max(15, rr);
    $('#cr').value = rr;
    argCompute();
  });
  $('#f-play').addEventListener('click', () => {
    if (arg.anim) { cancelAnimationFrame(arg.anim); arg.anim = 0; $('#f-play').textContent = 'Animate the trip around Γ'; return; }
    if (!arg.data) return;
    if (arg.i < 0) arg.i = 0;
    $('#f-play').textContent = 'Stop';
    arg.anim = requestAnimationFrame(argAnim);
  });
  sFig.cv.addEventListener('click', e => {
    if (!sFig.ax) return;
    const r = sFig.cv.getBoundingClientRect(), x = sFig.ax.invX(e.clientX - r.left), y = sFig.ax.invY(e.clientY - r.top);
    $('input[name=shape][value=circle]').checked = true;
    $('#cx').value = Math.max(-6, Math.min(6, Math.round(x * 10) / 10));
    $('#cy').value = Math.max(-6, Math.min(6, Math.round(y * 10) / 10));
    argCompute();
  });

  $('#topic').innerHTML = G.TOPICS.map(t => `<option>${esc(t)}</option>`).join('');
  $('#q-new').addEventListener('click', newQuestion);
  $('#topic').addEventListener('change', newQuestion);
  $('#opts').addEventListener('click', e => {
    const b = e.target.closest('.opt');
    if (!b || quiz.done) return;
    quiz.sel = +b.dataset.i;
    $$('#opts .opt').forEach(o => o.setAttribute('aria-checked', String(o === b)));
  });
  $('#q-submit').addEventListener('click', submit);
  $('#q-plot').addEventListener('click', () => { if (!quiz.q) return; if (!quiz.done) { quiz.done = true; quiz.peeked = true; $('#expl').textContent = quiz.q.explanation; $('#fb').textContent = 'Solution shown (not scored)'; $('#fb').className = 'fb note'; $$('#opts .opt').forEach((b, i) => { if (i === quiz.q.answer) b.classList.add('right'); }); } qFig.draw(); });
  $('#q-open').addEventListener('click', () => { const q = quiz.q; if (!q || !q.load) return; setInputs(q.load[0], q.load[1], q.load[2], ''); location.hash = 'nyquist'; });

  // ---------------- views ----------------
  const VIEWS = ['nyquist', 'bode', 'gain', 'argument', 'practice', 'notes'];
  let current = 'nyquist';
  function show() {
    const h = location.hash.slice(1);
    current = VIEWS.includes(h) ? h : 'nyquist';
    VIEWS.forEach(v => $(`#v-${v}`).classList.toggle('on', v === current));
    $$('.tabs a').forEach(a => { if (a.dataset.v === current) a.setAttribute('aria-current', 'page'); else a.removeAttribute('aria-current'); });
    $('#inputs').hidden = !['nyquist', 'bode', 'gain'].includes(current);
    if (current === 'gain' && st.S) gainUpdate(false);
    if (current === 'argument' && !arg.data) argCompute();
    if (current === 'practice' && !quiz.q) newQuestion();
    if (current !== 'argument' && arg.anim) { cancelAnimationFrame(arg.anim); arg.anim = 0; $('#f-play').textContent = 'Animate the trip around Γ'; }
    redrawAll();
  }
  window.addEventListener('hashchange', show);
  for (const t of $$('table.stack')) { const heads = [...t.querySelectorAll('thead th')].map(th => th.textContent); t.querySelectorAll('tbody tr').forEach(tr => [...tr.cells].forEach((td, i) => { td.dataset.l = heads[i] || ''; })); }

  // ---------------- boot ----------------
  const saved = store.get();
  if (saved.score) quiz.sc = { c: saved.score.c | 0, t: saved.score.t | 0, s: saved.score.s | 0 };
  scoreText();
  if (saved.expr) {
    $('#expr').value = saved.expr; $('#knum').value = saved.K ?? 1; $('#tnum').value = saved.T ?? 0; st.note = saved.note || '';
    const i = G.PRESETS.findIndex(p => p[1] === saved.expr && +p[2] === +saved.K && +p[3] === +saved.T);
    if (i >= 0) presetSel.value = String(i);
  }
  else { const p = G.PRESETS[0]; $('#expr').value = p[1]; $('#knum').value = p[2]; $('#tnum').value = p[3]; st.note = p[4]; presetSel.value = '0'; }
  if (!analyze()) { const p = G.PRESETS[0]; setInputs(p[1], p[2], p[3], p[4]); }
  show();
  window.__gcl = { st, analyze, setInputs, newQuestion, quiz, arg, argCompute, figs };
})();
