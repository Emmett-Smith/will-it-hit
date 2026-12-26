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
if (part === 'string') { // beads on the string, from the wide fit of Jan 20
  const E = L.eph('main'), all = O.prepare(J.obs['2024YR4'], J.sites), st = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')), f = C.fit(E, all.filter(o => o.sub < '2025-01-20T12'), st.t0, st.y), full = C.fit(E, all, st.t0, f.y), w = O.weak(E, f, O.END), t = C.tdbOf(C.utcMs('2032-12-19T00:00:00'));
  const B = s => O.target(E, f, w.map(x => x * s), O.END, C.IE).B, a = B(-1), b = B(1), l = Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); let ax = [0, 1, 2].map(k => (b[k] - a[k]) / l); if (ax[0] < 0) ax = ax.map(x => -x); // miss distance measured along this axis
  const X = s => B(s).reduce((q, x, k) => q + x * ax[k], 0), up = X(1) > X(-1) ? 1 : -1, x = [], y = [], find = v => { let lo = -5.5, hi = 3; for (let i = 0; i < 24; i++) { const m = (lo + hi) / 2; if (X(up * m) < v) lo = m; else hi = m; } return (lo + hi) / 2; };
  const want = [-3.6e6, -3e6, -2.5e6, -2e6, -1.6e6, -1.2e6, -9e5, -7e5, -5e5, -4e5, -3.4e5, -3e5, -2.6e5, -2.2e5, -1.6e5, -1e5, -6e4, -3e4, -1e4, 1e4, 3e4, 6e4, 1e5, 2e5, 4e5, 7e5, 1e6, 1.4e6, 1.8e6, 2.2e6];
  for (const v of want) { const s = find(v), p = C.propagate(E, f.t0, O.from(f, w.map(q => q * up * s)), t, 1e-4); x.push(X(up * s)); y.push(Array.from(p, q => R(q, 7))); }
  // where on the string is the Moon?
  let best = [1e99, 0]; for (let v = -4e5; v < 1e5; v += 10000) { const m = O.target(E, f, w.map(q => q * up * find(v)), O.END, C.IM); if (m.b < best[0]) best = [m.b, v]; }
  const truth = O.target(E, full, [0, 0, 0, 0, 0, 0], O.END, C.IE); save('string', { t, x, y, ax, moon: best[1], moonMiss: best[0], truth: truth.B.reduce((q, z, k) => q + z * ax[k], 0) }); console.log(x.map(Math.round).join(' '), 'moon', best, 'truth', truth.b, truth.r);
}
if (part === 'page') {
  const days = [0, 1, 2].flatMap(i => require(`./data/days${i}.json`)).sort((a, b) => a.d < b.d ? -1 : 1), st = require('./data/string.json'), S = require('./data/sentry.json'), hits = Object.assign({}, ...fs.readdirSync(__dirname + '/data').filter(f => /^hits-/.test(f)).map(f => require('./data/' + f))), solo = { ...require('./data/solo0.json'), ...require('./data/solo1.json') };
  const E = JSON.parse(fs.readFileSync(__dirname + '/data/eph.json')).main, obs = J.obs['2024YR4'], sites = {}; for (const o of obs) sites[o.s] = J.sites[o.s] || [0, 0, 0, 'James Webb Space Telescope'];
  const order = Object.keys(hits).sort((a, b) => hits[a].t < hits[b].t ? -1 : 1), H = {}; for (const k of order) H[k] = hits[k];
  const M = { price: Object.fromEntries(Object.entries(require('./data/prices.json')).map(([k, v]) => [k, { volume: Math.round(v.volume), price: v.price }])), model: require('./data/market.json') };
  fs.writeFileSync(__dirname + '/web/data.js', 'window.DATA=' + JSON.stringify({ days, nasa: S, solo, hits: H, market: M, string: st, obs, sites, eph: E, tableau: JSON.parse(fs.readFileSync(__dirname + '/data/dop853.json')) }) + ';\nwindow.ENGINE=' + JSON.stringify(['core.js', 'odds.js', 'engine.js'].map(f => fs.readFileSync(__dirname + '/' + f, 'utf8')).join('\n')) + ';\nwindow.MOON_JPG="data:image/jpeg;base64,' + fs.readFileSync(__dirname + '/data/moon.jpg').toString('base64') + '";\n'); console.log(fs.statSync(__dirname + '/web/data.js').size);
}
