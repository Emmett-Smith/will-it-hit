// How far to trust telescopes: for 18 dates, forecast where 2024 YR4 will pass in 2032, then score against where the full data now put it.
// Usage: node calibrate.js '{"floor":0.05,"clock":0.1,"nu":4}'   Higher score is better. "sigmas" is how far off each forecast was, in its own error bars.
const C = require('./core.js'), O = require('./odds.js'), L = require('./data/load.js'), J = require('./data/obs.json'), opt = JSON.parse(process.argv[2] || '{}'), nu = opt.nu === undefined ? 4 : opt.nu;
const E = L.eph('main'), all = O.prepare(J.obs['2024YR4'], J.sites, opt), a = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')), full = C.fit(E, all, a.t0, a.y, { nu }), T = O.target(E, full, [0, 0, 0, 0, 0, 0], O.END, C.IE);
let y = a.y, sum = 0; const out = [], days = ['2024-12-30', '2025-01-02', '2025-01-05', '2025-01-09', '2025-01-20', '2025-01-23', '2025-01-28', '2025-02-01', '2025-02-05', '2025-02-09', '2025-02-13', '2025-02-18', '2025-02-21', '2025-02-24', '2025-03-02', '2025-03-10', '2025-04-01', '2025-04-06'];
for (const d of days) {
  const f = C.fit(E, all.filter(o => o.sub < d + 'T12'), a.t0, y, { nu }); y = f.y; const w = O.weak(E, f, O.END), B = s => O.target(E, f, w.map(x => x * s), O.END, C.IE).B, off = s => B(s).reduce((q, x, k) => q + (x - T.B[k]) ** 2, 0);
  let best = 0; for (let s = -4; s <= 4; s += .2) if (off(s) < off(best)) best = s; let lo = best - .2, hi = best + .2; for (let i = 0; i < 20; i++) { const p = lo + (hi - lo) * .382, q = lo + (hi - lo) * .618; if (off(p) < off(q)) hi = q; else lo = p; }
  const s = (lo + hi) / 2, e = 1e-3, p = B(s + e), m = B(s - e), slope = Math.hypot(p[0] - m[0], p[1] - m[1], p[2] - m[2]) / 2 / e; sum += -s * s / 2 - Math.log(slope / 1e6); out.push(Math.abs(s).toFixed(1));
}
console.log(JSON.stringify(opt), 'score', (sum / days.length).toFixed(2), 'closest pass', Math.round(T.r), 'km, sigmas', out.join(' '));
