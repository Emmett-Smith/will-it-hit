// Runs in the browser, off the main thread: refits the orbit when you take telescopes away, and flies the string of possible asteroids past Earth.
(function (root) {
'use strict';
const C = root.Core || require('./core.js'), O = root.Odds || require('./odds.js'), { IE, IM, DAY } = C;
let E, all, first, last;
function unpack(j) { return new C.Ephem({ t0: j.t0, t1: j.t1, bodies: j.bodies.map(b => { const s = atob(b.b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return { ...b, data: new Float64Array(u.buffer) }; }) }); }
function load(d) { C.setTableau(d.tableau); E = unpack(d.eph); all = O.prepare(d.obs, d.sites); first = O.firstOrbit(E, all.filter(o => o.sub < '2024-12-28')); last = first.y; }
function refit(day, without) { const u = all.filter(o => o.sub < day && !without.includes(o.stn)); if (u.length < 8) return null; const f = C.fit(E, u, first.t0, last); return { d: day, n: u.length, ...O.summary(E, f, O.END) }; }

// The string: every possible asteroid lies on one thin curve, so fly a fixed set of beads on it once and place dots between beads.
// j: {t, x:[miss distance along the string], y:[state of each bead at time t]}
function beads(j) {
  const X = j.x, n = X.length, near = (c, r, d) => { const L = []; for (let x = c - r; x <= c + r; x += d) L.push(x); return L; };
  const want = [...near(0, 14000, 140), ...near(j.moon, 9000, 110), ...near(0, 60000, 1500), ...near(j.moon, 60000, 1500), ...near(-120000, 420000, 6000)]; for (let k = 0; k < 150; k++) { const u = 540000 * Math.pow(1.02, k); if (u < 3.4e6) { want.push(-u); if (u < 2.2e6) want.push(u); } }
  return [...new Set(want)].filter(x => x > X[0] && x < X[n - 1]).sort((a, b) => a - b);
}
const TIMES = (() => { const T = [], a = C.tdbOf(C.utcMs('2032-12-21T14:00:00')); for (let m = 0; m <= 2880; m += m >= 1320 && m < 1560 ? 5 : 30) T.push(a + 60 * m); return T; })();
function fly(eph, j) {
  const xs = beads(j), nT = TIMES.length, P = new Float32Array(xs.length * nT * 3), hit = new Float32Array(xs.length * 3), e = new Float64Array(3), m = new Float64Array(3), y = new Float64Array(6), X = j.x, n = X.length; let k = 1;
  xs.forEach((x, i) => {
    while (k < n - 3 && X[k + 1] < x) k++; // cubic between saved beads
    y.fill(0); for (let a = k - 1; a < k + 3; a++) { let l = 1; for (let b = k - 1; b < k + 3; b++) if (b !== a) l *= (x - X[b]) / (X[a] - X[b]); for (let q = 0; q < 6; q++) y[q] += l * j.y[a][q]; }
    const I = new C.Integrator(eph, j.t, y, 1, .1); let stuck = 0; hit[3 * i] = 0;
    for (let s = 0; s < nT; s++) {
      if (!stuck) while (I.t < TIMES[s]) {
        eph.pos(IE, I.t, e, 0); eph.pos(IM, I.t, m, 0); const re = Math.hypot(I.y[0] - e[0], I.y[1] - e[1], I.y[2] - e[2]), rm = Math.hypot(I.y[0] - m[0], I.y[1] - m[1], I.y[2] - m[2]);
        if (re < C.RE + 20 || rm < C.RM) { stuck = re < C.RE + 20 ? 1 : 2; const g = stuck === 1 ? C.geodetic(C.mulv(C.earthRot(I.t, 0), [I.y[0] - e[0], I.y[1] - e[1], I.y[2] - e[2]])) : [0, 0]; hit[3 * i] = stuck === 1 ? I.t : -I.t; hit[3 * i + 1] = g[0]; hit[3 * i + 2] = g[1]; break; }
        I.step(TIMES[s], Math.max(1, Math.min(1800, .08 * (re - C.RE) / 15, .08 * (rm - C.RM) / 15)));
      }
      if (stuck) { const t = Math.abs(hit[3 * i]), b = stuck === 1 ? IE : IM; if (stuck === 1 && s && !P._) { /* rides the turning Earth: filled in by the page */ } eph.pos(b, t, e, 0); eph.pos(b, TIMES[s], m, 0); const d = [I.y[0] - e[0], I.y[1] - e[1], I.y[2] - e[2]], w = stuck === 1 ? C.tmulv(C.earthRot(TIMES[s], 0), C.mulv(C.earthRot(t, 0), d)) : d; eph.pos(IE, TIMES[s], e, 0); for (let q = 0; q < 3; q++) P[3 * (i * nT + s) + q] = w[q] + m[q] - e[q]; }
      else { eph.pos(IE, TIMES[s], e, 0); for (let q = 0; q < 3; q++) P[3 * (i * nT + s) + q] = I.y[q] - e[q]; }
    }
  });
  const moon = new Float32Array(nT * 3), rot = [], sun = []; TIMES.forEach((t, s) => { eph.pos(IE, t, e, 0); eph.pos(IM, t, m, 0); for (let q = 0; q < 3; q++) moon[3 * s + q] = m[q] - e[q]; rot.push(C.earthRot(t, 0)); }); eph.pos(0, TIMES[60], m, 0); eph.pos(IE, TIMES[60], e, 0); for (let q = 0; q < 3; q++) sun.push(m[q] - e[q]);
  return { xs: Float64Array.from(xs), P, hit, moon, rot, sun, times: TIMES.map(t => C.msOf(t)) };
}
const API = { unpack, load, refit, fly, beads, TIMES };
if (typeof module !== 'undefined') module.exports = API; else {
  root.onmessage = ev => { const q = ev.data; if (q.load) { load(q.load); root.postMessage({ ready: 1 }); const F = fly(E, q.load.string); root.postMessage({ string: F }, [F.P.buffer]); } if (q.refit) root.postMessage({ id: q.id, day: refit(q.refit, q.without) }); };
}
})(typeof self !== 'undefined' ? self : globalThis);
