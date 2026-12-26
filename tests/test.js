const test = require('node:test'), assert = require('node:assert'), C = require('../core.js'), O = require('../odds.js'), L = require('../data/load.js'), J = require('../data/obs.json'), { fall, km } = require('../impactors.js'), eng = require('../engine.js');
const E = L.eph('main'), all = O.prepare(J.obs['2024YR4'], J.sites), first = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')), on = d => C.fit(E, all.filter(o => o.sub < d), first.t0, first.y);

test('eight years of flight stay within 20 km of NASA Horizons', () => {
  const R = require('../data/check.json'), I = new C.Integrator(E, R[0][0], R[0].slice(1), 1, 1e-5); for (const q of R.slice(1)) { I.to(q[0]); const d = Math.hypot(I.y[0] - q[1], I.y[1] - q[2], I.y[2] - q[3]); assert(d < 20, `${d} km off`); }
});
test('time conversion runs both ways', () => { for (const s of ['2008-10-07T02:45:44', '2016-12-31T12:00:00', '2025-02-18T00:00:00']) assert(Math.abs(C.msOf(C.tdbOf(C.utcMs(s))) - C.utcMs(s)) < 1); });
test('two-body fly-by gives the textbook miss distance', () => { const v = 13, b = 20000, r = 5e6, h = C.hyper(-Math.sqrt(r * r - b * b), b, 0, Math.sqrt(v * v + 2 * C.GM[C.IE] / r), 0, 0, C.GM[C.IE]); assert(Math.abs(h.vinf - v) < 1e-9); const q = C.GM[C.IE] / v / v; assert(Math.abs(h.rp - (Math.sqrt(q * q + h.b * h.b) - q)) < 1); });
test('all measurements put the 2032 pass within 2,200 km of NASA', () => { const f = C.fit(E, all, first.t0, first.y), q = O.target(E, f, [0, 0, 0, 0, 0, 0], O.END, C.IE); assert(Math.abs(q.r - 278000) < 2200, q.r); });
test('the odds formula agrees with counting random asteroids', () => {
  const f = on('2025-02-08T12'), c = O.chance(E, f, O.END), r = C.rng(11), n = 3000, R = 5 * c.Rc; let hit = 0; for (let i = 0; i < n; i++) if (O.target(E, f, Array.from({ length: 6 }, () => r.g()), O.END, C.IE).b < R) hit++;
  const want = c.hits.reduce((s, h) => s + O.disc(h.m, h.G, R).p, 0), se = Math.sqrt(want * (1 - want) / n); assert(Math.abs(hit / n - want) < 3.5 * se, `${hit / n} counted, ${want} computed`);
});
test('in early January there are two separate ways to hit, and both are counted', () => { const c = O.chance(E, on('2025-01-03T12'), O.END); assert(c.hits.filter(h => h.p > 1e-5).length === 2); });
test('later measurements never leak into an earlier day', () => { const o = J.obs['2024YR4']; assert(o.every(q => Date.parse(q.sub + 'Z') > Date.parse(q.t))); });
test('possible impacts lie between the eastern Pacific and South Asia, as published', () => { const F = eng.fly(E, require('../data/string.json')), lon = [], lat = []; for (let i = 0; i < F.xs.length; i++) if (F.hit[3 * i] > 0) { lat.push(F.hit[3 * i + 1]); lon.push(F.hit[3 * i + 2]); } assert(Math.min(...lon) > -125 && Math.max(...lon) < 95 && Math.min(...lat) > -5 && Math.max(...lat) < 30); assert(lon.length > 100); });
test('2024 BX1 comes down within 10 km and 5 s of the real fireball near Berlin', () => { const k = '2024BX1', e = require('../data/impacts.json')[k], eph = L.eph(k), obs = O.prepare(J.obs[k], J.sites); let f = O.firstOrbit(eph, obs); f = C.fit(eph, obs, f.t0, f.y); const q = fall(eph, f.t0, f.y, e.alt, obs[0].dut1); assert(km([q.lat, q.lon], [e.lat, e.lon]) < 10); assert(Math.abs(C.msOf(q.t) - Date.parse(e.t + 'Z')) < 5000); });
test('a fair game: chance of ever reaching 3% is below today divided by 3%', () => { const { reach, S } = require('../market.js'); const i = S.findIndex(r => r.date === '2025-Feb-13'), p = reach(i, .03, 20000); assert(p < 2.1 / 3 + .01 && p > .4, p); });
