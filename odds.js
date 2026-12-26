// From telescope measurements to the chance of a hit: weights, first guess of the orbit, and impact probability.
(function (root) {
'use strict';
const C = typeof require !== 'undefined' ? require('./core.js') : root.Core, { AS, D2R, DAY, RE, GM, IE, IM, AU } = C;

// ---------- how much to trust each measurement ----------
// Station values from Veres et al. 2017 (Icarus 296, 139), the table NASA's orbit group published. Everyone else gets 1 arcsecond.
const STATION = { '703': .8, '691': .6, '644': .6, 'D29': 1, 'E12': .75, 'F51': .2, 'F52': .2, 'G96': .5, 'H01': .3, '568': .5, '608': .6, 'J75': 1, 'J04': .4, '645': .3, '673': .3, '699': .8, '704': 1, 'W84': .5, '950': .5, 'I41': .8, 'T05': .8, 'T08': .8, 'M22': .8, 'W68': .8, 'C51': 1, 'T09': .3, 'T12': .3, 'T14': .3, 'K91': .4, 'K92': .4, 'K93': .4, 'W85': .4, 'W86': .4, 'W87': .4, 'Q63': .4, 'Q64': .4, 'V37': .4, 'F65': .4, 'E10': .4, 'Z24': .4, 'Z31': .4, 'V39': .4 };
function prepare(list, sites, opt = {}) { // raw records -> weighted observations
  const L = list.map(o => ({ t: C.tdbOf(C.utcMs(o.t)), utc: o.t, sub: o.sub, stn: o.s, ra: o.ra * D2R, dec: o.dec * D2R, r: o.r, cat: o.cat, mag: o.mag, dut1: o.u || 0, space: o.space, site: o.rove || (sites[o.s] && sites[o.s].slice(0, 3)) })), night = {};
  for (const o of L) { const k = o.stn + Math.floor((o.t / DAY) * 1 + (o.site ? Math.atan2(o.site[1], o.site[0]) / 2 / Math.PI : 0)); (night[k] = night[k] || []).push(o); }
  // Learned from how telescopes disagreed with each other up to Jan 25, 2025, before the odds peaked (calibrate.js):
  // reported errors are honest on most nights, plus 0.02 arcsec and 0.06 s of clock error shared by the whole night. See weighNights for the bad nights.
  const floor = opt.floor === undefined ? .05 : opt.floor, clock = opt.clock === undefined ? .1 : opt.clock;
  for (const k in night) for (const o of night[k]) {
    const n = night[k].length, base = (/USNO|UCAC/.test(o.cat) ? 1.5 : STATION[o.stn] || 1) * Math.sqrt(Math.max(1, n / 4));
    const s = q => o.r ? Math.sqrt(Math.min(o.r[q], 3) ** 2 + n * floor ** 2) : base;
    o.night = k; o.sra = s(0); o.sdec = s(1); o.st = (o.r ? clock : .5) * Math.sqrt(n);
  }
  return L;
}

// ---------- first guess ----------
// One tracklet gives direction and drift across the sky. Try many distances and speeds along the line of sight, keep what fits.
function guesses(eph, obs, nR = 24, nV = 15) {
  C.placeObs(eph, obs); const a = obs[0]; let last = obs.filter(o => o.t - a.t < 1.2 * DAY).pop(); if (last === a) last = obs[1];
  const mid = (a.t + last.t) / 2, S = obs.filter(o => o.t <= last.t); let n = S.length, st = 0, sr = 0, sd = 0, tt = 0, tr = 0, td = 0;
  for (const o of S) { const x = o.t - mid, r = C.wrap(o.ra - a.ra), d = o.dec; st += x; sr += r; sd += d; tt += x * x; tr += x * r; td += x * d; }
  const q = n * tt - st * st, ar = (n * tr - st * sr) / q, ad = (n * td - st * sd) / q, r0 = a.ra + (sr - ar * st) / n, d0 = (sd - ad * st) / n;
  const e = new Float64Array(3), v = new Float64Array(3), o0 = S.reduce((p, o) => Math.abs(o.t - mid) < Math.abs(p.t - mid) ? o : p), h = 30, m = o0.space ? null : t => C.tmulv(C.earthRot(t, o0.dut1), o0.site);
  eph.pos(IE, mid, e, 0); eph.vel(IE, mid, v, 0); const s0 = m ? m(mid) : o0.space, s1 = m ? m(mid + h) : o0.space, sun = new Float64Array(3), sv = new Float64Array(3); eph.pos(0, mid, sun, 0); eph.vel(0, mid, sv, 0);
  const cr = Math.cos(r0), sR = Math.sin(r0), cd = Math.cos(d0), sD = Math.sin(d0), u = [cd * cr, cd * sR, sD], ur = [-cd * sR, cd * cr, 0], ud = [-sD * cr, -sD * sR, cd], out = [];
  for (let i = 0; i < nR; i++) { const rho = AU * Math.pow(10, -3.9 + 3.6 * i / (nR - 1)); for (let j = 0; j < nV; j++) { const rr = -28 + 56 * j / (nV - 1), y = new Float64Array(6); for (let k = 0; k < 3; k++) { y[k] = e[k] + s0[k] + rho * u[k]; y[3 + k] = v[k] + (s1[k] - s0[k]) / h + rr * u[k] + rho * (ar * ur[k] + ad * ud[k]); }
    const R = Math.hypot(y[0] - sun[0], y[1] - sun[1], y[2] - sun[2]), V2 = (y[3] - sv[0]) ** 2 + (y[4] - sv[1]) ** 2 + (y[5] - sv[2]) ** 2, en = V2 / 2 - GM[0] / R; if (en > -30) continue; out.push({ t0: mid, y, rho, rr }); } }
  return out;
}
const score = (eph, g, obs) => { const T = obs.map(o => o.t), p = new C.Path(eph, g.t0, g.y, Math.min(g.t0, ...T) - 3000, Math.max(g.t0, ...T) + 100); C.setWeights(p, obs); let c = 0; for (const r of C.residuals(p, obs, new Float64Array(2 * obs.length))) c += r * r; return c; };
function firstOrbit(eph, obs) {
  const S = obs.filter(o => o.t - obs[0].t < 4 * DAY); let best = null;
  const G = guesses(eph, S).map(g => ({ ...g, c: score(eph, g, S) })).sort((a, b) => a.c - b.c);
  for (const g of G.slice(0, 8)) { let f; try { f = C.fit(eph, S, g.t0, g.y, { nu: 0, iters: 15 }); } catch (e) { continue; } if (isFinite(f.chi) && (!best || f.chi < best.chi)) best = f; }
  return best;
}

// ---------- chance of hitting ----------
const erf = x => { const z = Math.abs(x), t = 1 / (1 + 0.5 * z), r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? 1 - r : r - 1; };
// whitened orbit: y = y0 + S z, z = six independent bell curves
const from = (f, z) => { const y = Float64Array.from(f.y); for (let i = 0; i < 6; i++) for (let k = 0; k < 6; k++) y[i] += f.S[i * 6 + k] * z[k]; return y; };
// Which way can the orbit slide most? The direction in z that moves the future the furthest.
function target(eph, f, z, t1, body) { const e = C.encounter(eph, f.t0, from(f, z), t1, Math.max(f.t0, t1 - 14 * DAY)), q = body === IM ? e.moon : e.earth; return q; }
// Chance that a stretched 2D bell curve, mean m, spread G (2x6), covers a disc of radius R at the origin
function disc(m, G, R) {
  let a = 0, b = 0, d = 0; for (let k = 0; k < 6; k++) { a += G[0][k] ** 2; b += G[0][k] * G[1][k]; d += G[1][k] ** 2; }
  const th = 0.5 * Math.atan2(2 * b, a - d), c = Math.cos(th), s = Math.sin(th), l1 = Math.sqrt(Math.max(0, a * c * c + 2 * b * c * s + d * s * s)), l2 = Math.sqrt(Math.max(1e-6, a * s * s - 2 * b * c * s + d * c * c)), u = m[0] * c + m[1] * s, v = -m[0] * s + m[1] * c;
  let p = 0; const n = 400; for (let i = 0; i < n; i++) { const w = R * (2 * (i + .5) / n - 1), h = Math.sqrt(R * R - w * w), x = (w - v) / l2; if (Math.abs(x) > 9) continue; p += Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI) / l2 * (2 * R / n) * 0.5 * (erf((u + h) / l1 / Math.SQRT2) - erf((u - h) / l1 / Math.SQRT2)); }
  // l2 far smaller than a slice: the curve is a line
  if (l2 < R / 60) { const h = Math.abs(v) < R ? Math.sqrt(R * R - v * v) : 0; p = 0.5 * (erf((u + h) / l1 / Math.SQRT2) - erf((u - h) / l1 / Math.SQRT2)); }
  return { p: Math.max(0, p), l1, l2 };
}
function basis(S) { let k = [0, 0, 1], d = S[2]; const e = [k[0] - d * S[0], k[1] - d * S[1], k[2] - d * S[2]], n = Math.hypot(...e), y = e.map(x => x / n), x = [y[1] * S[2] - y[2] * S[1], y[2] * S[0] - y[0] * S[2], y[0] * S[1] - y[1] * S[0]]; return [x, y]; }
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
// Slide along the weak direction and find every place where the string of possible asteroids sweeps over the planet (there can be two),
// then measure the bell curve at each and add them up.
function chance(eph, f, t1, body = IE, opt = {}) {
  const w = opt.weak || weak(eph, f, t1), N = opt.n || 61, span = opt.span || 5.5, line = [], g = (Math.sqrt(5) - 1) / 2;
  const at = s => { const q = target(eph, f, w.map(x => x * s), t1, body); return { s, q, r: q.b }; };
  for (let i = 0; i < N; i++) line.push(at(-span + 2 * span * i / (N - 1)));
  const hits = []; let near = null;
  for (let k = 0; k < N; k++) {
    const L = line[Math.max(0, k - 1)], R = line[Math.min(N - 1, k + 1)]; if (line[k].r > L.r || line[k].r > R.r || (k && line[k].r === L.r)) continue;
    let lo = L.s, hi = R.s, a = at(hi - g * (hi - lo)), b = at(lo + g * (hi - lo));
    for (let i = 0; i < 28; i++) { if (a.r < b.r) { hi = b.s; b = a; a = at(hi - g * (hi - lo)); } else { lo = a.s; a = b; b = at(lo + g * (hi - lo)); } }
    const o = a.r < b.r ? a : b, z = w.map(x => x * o.s), q0 = o.q, [X, Y] = basis(q0.S), G = [new Float64Array(6), new Float64Array(6)], slope = Math.max(1, Math.abs(R.r - o.r) / Math.max(1e-9, Math.abs(R.s - o.s)), Math.abs(L.r - o.r) / Math.max(1e-9, Math.abs(L.s - o.s))), dz = Math.min(.3, 1500 / slope);
    for (let j = 0; j < 6; j++) { const u = z.slice(), v = z.slice(); u[j] += dz; v[j] -= dz; const p = target(eph, f, u, t1, body), n = target(eph, f, v, t1, body); G[0][j] = (dot(p.B, X) - dot(n.B, X)) / (2 * dz); G[1][j] = (dot(p.B, Y) - dot(n.B, Y)) / (2 * dz); }
    const m = [dot(q0.B, X), dot(q0.B, Y)]; for (let j = 0; j < 6; j++) { m[0] -= G[0][j] * z[j]; m[1] -= G[1][j] * z[j]; }
    const Rc = body === IM ? C.captureRadius(q0.vinf, C.RM, GM[IM]) : C.captureRadius(q0.vinf), d = disc(m, G, Rc), h = { p: d.p, s: o.s, miss: o.r, Rc, vinf: q0.vinf, t: q0.t, l1: d.l1, l2: d.l2, G, m, z, X, Y };
    if (!near || h.miss < near.miss) near = h; if (h.miss < 10 * Rc) hits.push(h);
  }
  hits.sort((a, b) => b.p - a.p); const top = hits[0] || near; return { ...top, p: hits.reduce((s, h) => s + h.p, 0), hits, line, weak: w };
}
function weak(eph, f, t1) { // six test moves, one far-future displacement each; strongest combination wins
  const t = Math.min(t1, f.t0 + 2900 * DAY) - 9 * DAY, y0 = C.propagate(eph, f.t0, f.y, t, 1e-4), J = [], e = .02; for (let k = 0; k < 6; k++) { const z = new Array(6).fill(0); z[k] = e; const p = C.propagate(eph, f.t0, from(f, z), t, 1e-4); J.push([p[0] - y0[0], p[1] - y0[1], p[2] - y0[2]]); }
  const M = new Float64Array(36); for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) M[6 * i + j] = dot(J[i], J[j]); const E = C.eigen(M, 6); let b = 0; for (let i = 1; i < 6; i++) if (E.val[i] > E.val[b]) b = i; const w = []; for (let i = 0; i < 6; i++) w.push(E.V[6 * i + b]); const l = Math.hypot(...w); const g = l * (w[w.reduce((a, x, i) => Math.abs(x) > Math.abs(w[a]) ? i : a, 0)] < 0 ? -1 : 1); return w.map(x => x / g);
}
// ---------- what the page needs to know about one fit ----------
const END = C.tdbOf(C.utcMs('2032-12-30T00:00:00'));
function summary(eph, f, t1) {
  const c = chance(eph, f, t1), m = chance(eph, f, t1, IM, { weak: c.weak }), r = (x, d) => +x.toPrecision(d);
  const at = s => { const n = c.line.length, u = (s + 5.5) / 11 * (n - 1), i = Math.floor(u), g = u - i; return [0, 1, 2].map(k => c.line[i].q.B[k] * (1 - g) + c.line[i + 1].q.B[k] * g); };
  return { p: r(100 * c.p, 4), moon: r(100 * m.p, 3), sig3: Math.round(1.5 * Math.hypot(...[0, 1, 2].map(k => at(1)[k] - at(-1)[k]))), b: c.line.map(q => q.q.B.map(x => Math.round(x))), t: c.line.map(q => Math.round(q.q.t - END)), hits: c.hits.map(h => ({ s: r(h.s, 4), p: r(100 * h.p, 3) })) };
}
const API = { END, summary, STATION, prepare, guesses, score, firstOrbit, from, target, chance, weak, disc, basis, erf };
if (typeof module !== 'undefined') module.exports = API; else root.Odds = API;
})(typeof self !== 'undefined' ? self : this);
