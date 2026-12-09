// Run from the repository root:  node tests/test_engine.js
const G = require(process.argv[2] || require('path').join(__dirname, '..', 'engine.js'));
const cases = [
  ['K/(s*(s+1)*(s+2))', 2, 0, 0, 'GM=3'], ['K/(s*(s+1)*(s+2))', 10, 0, 2], ['K/((s+1)*(s+2)*(s+3))', 20, 0, 0], ['K/(s^2*(s+1))', 1, 0, 2],
  ['K*(s+1)/(s^2*(s+10))', 10, 0, 0], ['K*(s+1)/(s*(s-1))', 2, 0, 0], ['K*(s+1)/(s*(s-1))', 0.5, 0, 2], ['K*(s+3)/((s-1)*(s+5))', 4, 0, 0],
  ['K/((s-1)*(s+2)*(s+3))', 8, 0, 0], ['K/((s-1)*(s+2)*(s+3))', 3, 0, 1], ['K/((s-1)*(s+2)*(s+3))', 20, 0, 2], ['K/(s+1)', 2, 1, 0], ['K/(s+1)', 3, 1, 2],
  ['K/((s^2+4)*(s+1))', 1, 0, 2], ['K*(2-s)/(s*(s+1))', 0.3, 0, 0], ['K*(s+2)/(s*(s+1)*(s+5)*(s+10))', 50, 0, 0], ['K*(1-s)/(1+s)', 0.5, 0, 0],
  ['10(s+2)/(s(s+1)(s^2+2s+5))', 1, 0, 2], ['2Ks/(s+1)^2/(s+3)', 1, 0, null], ['(s+1)/((s+1)*(s+2)*(s-3))', 1, 0, null],
];
let ok = true;
for (const [e, K, T, Zexp] of cases) {
  const t = Date.now();
  const S = G.fromExpr(e, K, T), r = G.nyquist(S);
  const dt = Date.now() - t;
  let flag = '';
  if (Zexp !== null && r.Z !== Zexp) { flag += ' <<< Z MISMATCH'; ok = false; }
  if (r.Zpoly !== undefined && r.Zpoly !== r.Z && !r.marginal) { flag += ' <<< POLY MISMATCH'; ok = false; }
  const gm = r.gm ? `GM=${G.fmt(r.gm.gm)} (${G.fmt(r.gm.gmDb)} dB) w=${G.fmt(r.gm.w)}` : 'GM=inf';
  const pm = r.pm ? `PM=${G.fmt(r.pm.pm)} w=${G.fmt(r.pm.w)}` : 'PM=-';
  console.log(`${e.padEnd(34)} K=${String(K).padEnd(4)} T=${T} P=${r.P} N=${r.N} Z=${r.Z} Zp=${r.Zpoly} marg=${r.marginal} wind=${r.windRaw.toFixed(4)} pts=${r.Lclosed.length} ${dt}ms | ${gm} ${pm} realx=[${r.realX.slice(0, 3).map(c => G.fmt(c.L.re))}] R0=${G.fmt(r.R0)}${flag}`);
  G.bode(S); G.endpoints(S);
}
console.log('\nK sweeps');
for (const [e, T] of [['K/(s*(s+1)*(s+2))', 0], ['K/((s-1)*(s+2)*(s+3))', 0], ['K/(s+1)', 1], ['K*(s+1)/(s*(s-1))', 0], ['(s+K)/(s*(s-1))', 0]]) {
  const t = Date.now(); const k = G.kSweep(e, T);
  console.log(e, T, k.ok ? k.method : k.msg, k.intervals.map(iv => G.intervalStr(iv, k.kmin, k.kmax)), k.crit.slice(0, 6).map(c => G.fmt(c)), `${Date.now() - t}ms`);
}
console.log('\nRoots check', G.rootsStr(G.roots([1, 6, 11, 6])), '|', G.rootsStr(G.roots([1, 2, 1])), '|', G.rootsStr(G.roots([1, 1, 4, 4])), '|', G.rootsStr(G.roots([1, 3, 3, 1])));
console.log('\nQuiz');
for (const tp of G.TOPICS) {
  for (let i = 0; i < 25; i++) {
    const q = G.makeQuestion(tp);
    if (q.options.length !== 4 || new Set(q.options).size !== 4 || !(q.answer >= 0 && q.answer < 4)) { console.log('BAD', tp, q.options, q.answer); ok = false; }
  }
  console.log('ok', tp);
}
for (const bad of ['', 's^0.5', 'exp(-s)', 'foo(s)', 's/(0)', 's^2/(s+1)', '(s+1', 's+)']) {
  try { G.fromExpr(bad, 1, 0); console.log('NO ERROR for', JSON.stringify(bad)); ok = false; } catch (e) { console.log('err', JSON.stringify(bad), '->', e.message); }
}
console.log(ok ? 'ALL OK' : 'FAILURES');
