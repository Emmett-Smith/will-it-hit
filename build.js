// Everything the page shows by default: the odds for every day that new measurements arrived, the string of possible asteroids, and the real impacts.
const fs = require('fs'), C = require('./core.js'), O = require('./odds.js'), L = require('./data/load.js'), J = require('./data/obs.json'), { fall, km } = require('./impactors.js'), part = process.argv[2];
const DAYS = (() => { const s = new Set(J.obs['2024YR4'].map(o => { const t = Date.parse(o.sub + 'Z'); return new Date(Math.ceil((t - 43200000) / 86400000) * 86400000 + 43200000).toISOString().slice(0, 13); })); return [...s].sort().slice(2); })();
const save = (n, o) => fs.writeFileSync(`${__dirname}/data/${n}.json`, JSON.stringify(o)), R = (x, d = 0) => +x.toFixed(d);
if (part === 'days') {
  const [a, b] = process.argv.slice(3).map(Number), E = L.eph('main'), all = O.prepare(J.obs['2024YR4'], J.sites), t1 = O.END, st = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')), out = []; let y = st.y;
  DAYS.forEach((d, i) => { if (i % b !== a) return; const u = all.filter(o => o.sub < d), f = C.fit(E, u, st.t0, y); y = f.y; out.push({ d, n: u.length, ...O.summary(E, f, t1) }); }); save('days' + a, out);
}
if (part === 'solo') { // drop one telescope at a time on the peak day
  const [a, b] = process.argv.slice(3).map(Number), E = L.eph('main'), all = O.prepare(J.obs['2024YR4'], J.sites).filter(o => o.sub < '2025-02-18T12'), st = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')), f0 = C.fit(E, all, st.t0, st.y), out = {};
  [...new Set(all.map(o => o.stn))].forEach((k, i) => { if (i % b !== a) return; const f = C.fit(E, all.filter(o => o.stn !== k), st.t0, f0.y); out[k] = R(100 * O.chance(E, f, O.END).p, 3); }); save('solo' + a, out);
}
if (part === 'hits') { // the thirteen: where the forecast pointed as measurements came in
  const T = require('./data/impacts.json'), out = {};
  for (const k of process.argv[3].split(',')) {
    const eph = L.eph(k), all = O.prepare(J.obs[k], J.sites), e = T[k], n = all.length, cuts = [...new Set([4, 6, 9, 15, 30, 60, 120, 240, n].filter(c => c <= n && (c >= 6 || n < 9)))].sort((a, b) => a - b), steps = [];
    for (const c of cuts) { const obs = all.slice(0, c); let f; try { f = O.firstOrbit(eph, obs); f = C.fit(eph, obs, f.t0, f.y); } catch (x) { continue; } const r = C.rng(3), pts = [], N = c === n ? 400 : 200; let hit = 0; for (let i = 0; i < N; i++) { const q = fall(eph, f.t0, O.from(f, Array.from({ length: 6 }, () => r.g())), e.alt, obs[0].dut1); if (q && q.lat !== undefined) { hit++; if (pts.length < 150) pts.push([R(q.lat, 2), R(q.lon, 2)]); } }
      const q = fall(eph, f.t0, f.y, e.alt, obs[0].dut1), s = { n: c, before: R((C.tdbOf(C.utcMs(e.t)) - obs[c - 1].t) / 3600, 1), hit: R(hit / N, 2), pts }; if (q && q.lat !== undefined) { s.at = [R(q.lat, 3), R(q.lon, 3)]; s.off = R(km(s.at, [e.lat, e.lon]), 1); s.dt = R(C.msOf(q.t) / 1000 - Date.parse(e.t + 'Z') / 1000); } const ds = pts.map(p => km(p, s.at || pts[0])).sort((a, b) => a - b); s.r90 = ds.length ? R(ds[Math.floor(.9 * ds.length)], 0) : null; steps.push(s); }
    out[k] = { ...e, steps }; const z = steps[steps.length - 1]; console.log(k, z.n, 'off', z.off, 'km', z.dt, 's', 'hit', z.hit, 'r90', z.r90, steps.map(s => s.n + ':' + s.hit + ':' + s.off).join(' '));
  } save('hits-' + process.argv[3].slice(0, 6), out);
}
