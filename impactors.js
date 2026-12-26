// The same code on asteroids that really hit. Fit the orbit, follow it into the air, compare with where the fireball was seen.
const C = require('./core.js'), O = require('./odds.js'), L = require('./data/load.js'), J = require('./data/obs.json');
function fall(eph, t0, y0, alt, dut1, maxDays = 4) { // follow one orbit down to a height above the ground
  const I = new C.Integrator(eph, t0, y0, 1, 1e-4), P = new Float64Array(3), V = new Float64Array(3), end = Math.min(eph.t1 - 10, t0 + maxDays * C.DAY); let prev = null, low = 1e30;
  const look = (t, y) => { eph.pos(C.IE, t, P, 0); const d = [y[0] - P[0], y[1] - P[1], y[2] - P[2]], g = C.geodetic(C.mulv(C.earthRot(t, dut1), d)); return { t, lat: g[0], lon: g[1], h: g[2], r: Math.hypot(...d), d }; };
  while (I.t < end) {
    const a = look(I.t, I.y); if (a.h < alt) return null; if (prev && a.r > prev.r && a.r > 5e4) return { miss: low }; low = Math.min(low, a.r); prev = a;
    const back = [I.t, I.y.slice(), I.f.slice(), I.h]; I.step(end, Math.max(2, Math.min(3600, 0.1 * (a.r - C.RE) / 15))); let b = look(I.t, I.y);
    if (b.h < alt) { let lo = 0, hi = I.t - back[0], q; for (let i = 0; i < 40; i++) { const m = (lo + hi) / 2, s = new C.Integrator(eph, back[0], back[1], 1, 1e-4); s.to(back[0] + m); q = look(s.t, s.y); if (q.h > alt) lo = m; else hi = m; if (hi - lo < .02) break; }
      eph.vel(C.IE, q.t, V, 0); return q; }
  }
  return { miss: low };
}
const km = (a, b) => { const r = C.D2R, d = Math.sin(a[0] * r) * Math.sin(b[0] * r) + Math.cos(a[0] * r) * Math.cos(b[0] * r) * Math.cos((a[1] - b[1]) * r); return 6371 * Math.acos(Math.min(1, d)); };
module.exports = { fall, km };
if (require.main === module) {
  const T = require('./data/impacts.json'), only = process.argv[2];
  for (const k in T) { if (only && !only.split(',').includes(k)) continue; const eph = L.eph(k), obs = O.prepare(J.obs[k], J.sites), e = T[k]; let f = O.firstOrbit(eph, obs); f = C.fit(eph, obs, f.t0, f.y);
    const u = obs[0].dut1, c = fall(eph, f.t0, f.y, e.alt, u), true_ = [e.lat, e.lon], r = C.rng(3), pts = []; let hit = 0; const n = 300; for (let i = 0; i < n; i++) { const q = fall(eph, f.t0, O.from(f, Array.from({ length: 6 }, () => r.g())), e.alt, u); if (q && q.lat !== undefined) { hit++; pts.push(km([q.lat, q.lon], true_)); } } pts.sort((a, b) => a - b);
    console.log(k, 'obs', obs.length, 'arc h', ((obs[obs.length - 1].t - obs[0].t) / 3600).toFixed(1), 'chi', (f.chi / f.m).toFixed(2), 'hit', (hit / n).toFixed(2), c && c.lat !== undefined ? `pred ${c.lat.toFixed(2)},${c.lon.toFixed(2)} ${new Date(C.msOf(c.t)).toISOString().slice(0, 19)}  true ${e.lat},${e.lon} ${e.t}  off ${km([c.lat, c.lon], true_).toFixed(0)} km` : 'miss ' + (c && c.miss), 'samples from truth km p10/50/90', [.1, .5, .9].map(q => pts[Math.floor(q * pts.length)]?.toFixed(0)).join('/')); }
}
