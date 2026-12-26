// Orbit physics from scratch: time, Earth rotation, forces, integrator, telescope model, orbit fit.
// km and seconds. Times are seconds past J2000 (TDB). Positions are measured from the solar system's center of mass.
(function (root) {
'use strict';
const C = 299792.458, AU = 149597870.7, DAY = 86400, RE = 6378.137, FL = 1 / 298.257223563, RM = 1737.4, D2R = Math.PI / 180, AS = D2R / 3600;
const NAMES = ['sun', 'mercury', 'venus', 'earth', 'moon', 'mars', 'jupiter', 'saturn', 'uranus', 'neptune'];
const GM = [132712440041.279419, 22031.868551, 324858.592, 398600.435507, 4902.800118, 42828.375816, 126712764.1, 37940584.8418, 5794556.4, 6836527.10058];
const IE = 3, IM = 4, J2 = 1.08262545e-3;

// ---------- time ----------
const LEAP = [[2009, 33], [2012.5, 34], [2015.5, 35], [2017, 36], [1e9, 37]];
function utcMs(s) { return Date.parse(/Z$/.test(s) ? s : s + 'Z'); }
function leap(ms) { const y = 1970 + ms / 31556952000; for (const [a, b] of LEAP) if (y < a) return b; }
function tdbOf(ms) { // UTC milliseconds -> TDB seconds past J2000
  const tt = (ms - 946728000000) / 1000 + leap(ms) + 32.184, g = 6.2400601 + 1.99096871e-7 * tt;
  return tt + 0.001657 * Math.sin(g + 0.01671 * Math.sin(g));
}
function msOf(t) { let ms = t * 1000 + 946728000000 - 69184; ms -= tdbOf(ms) * 1000 - t * 1000; return ms - (tdbOf(ms) - t) * 1000; }

// ---------- planets: Chebyshev series fitted to JPL Horizons ----------
class Ephem {
  constructor(j) { // {t0, bodies:[{seg,deg,n,data:Float64Array}]}
    this.t0 = j.t0; this.t1 = j.t1; this.b = j.bodies; this.T = new Float64Array(24); this.U = new Float64Array(24);
  }
  pos(i, t, out, o) {
    const b = this.b[i], u = (t - this.t0) / b.seg; let k = Math.floor(u); if (k < 0) k = 0; if (k >= b.n) k = b.n - 1;
    const x = 2 * (u - k) - 1, d = b.deg + 1, D = b.data; let p = k * 3 * d;
    for (let a = 0; a < 3; a++, p += d) { let b1 = 0, b2 = 0; for (let j = d - 1; j > 0; j--) { const q = 2 * x * b1 - b2 + D[p + j]; b2 = b1; b1 = q; } out[o + a] = x * b1 - b2 + D[p]; }
  }
  vel(i, t, out, o) {
    const b = this.b[i], u = (t - this.t0) / b.seg; let k = Math.floor(u); if (k < 0) k = 0; if (k >= b.n) k = b.n - 1;
    const x = 2 * (u - k) - 1, d = b.deg + 1, D = b.data, U = this.U; U[0] = 1; U[1] = 2 * x; for (let j = 2; j < d; j++) U[j] = 2 * x * U[j - 1] - U[j - 2];
    let p = k * 3 * d; for (let a = 0; a < 3; a++, p += d) { let s = 0; for (let j = 1; j < d; j++) s += j * U[j - 1] * D[p + j]; out[o + a] = s * 2 / b.seg; }
  }
  all(t, out) { for (let i = 0; i < 10; i++) this.pos(i, t, out, 3 * i); return out; }
}

// ---------- Earth orientation ----------
function earthRot(t, dut1) { // inertial -> Earth-fixed 3x3 (row major)
  const T = t / DAY / 36525, ms = msOf(t), ut1 = (ms - 946728000000) / 1000 / DAY + dut1 / DAY;
  const ze = (2.650545 + T * (2306.083227 + T * (0.2988499 + T * 0.01801828))) * AS, z = (-2.650545 + T * (2306.077181 + T * (1.0927348 + T * 0.01826837))) * AS, th = T * (2004.191903 + T * (-0.4294934 - T * 0.04182264)) * AS;
  const eps = (84381.406 - 46.836769 * T) * AS;
  const l = (134.96340251 + 477198.8675605 * T) * D2R, lp = (357.52910918 + 35999.0502911 * T) * D2R, F = (93.27209062 + 483202.0174577 * T) * D2R, D = (297.85019547 + 445267.1114469 * T) * D2R, O = (125.04455501 - 1934.1362619 * T) * D2R;
  const N = [[O, -171996 - 174.2 * T, 92025 + 8.9 * T], [2 * (F - D + O), -13187 - 1.6 * T, 5736 - 3.1 * T], [2 * (F + O), -2274, 977], [2 * O, 2062, -895], [lp, 1426 - 3.4 * T, 54], [l, 712, -7], [lp + 2 * (F - D + O), -517, 224], [2 * F + O, -386, 200], [l + 2 * (F + O), -301, 129], [-lp + 2 * (F - D + O), 217, -95], [l - 2 * D, -158, -1], [2 * (F - D) + O, 129, -70], [-l + 2 * (F + O), 123, -53]];
  let dp = 0, de = 0; for (const n of N) { dp += n[1] * Math.sin(n[0]); de += n[2] * Math.cos(n[0]); } dp *= 1e-4 * AS; de *= 1e-4 * AS;
  const era = 2 * Math.PI * (0.7790572732640 + 1.00273781191135448 * ut1), gst = era + (0.014506 + T * (4612.156534 + T * 1.3915817)) * AS + dp * Math.cos(eps);
  const P = mul(R3(-z), mul(R2(th), R3(-ze))), Nn = mul(R1(-(eps + de)), mul(R3(-dp), R1(eps)));
  return mul(R3(gst), mul(Nn, P));
}
const R1 = a => { const c = Math.cos(a), s = Math.sin(a); return [1, 0, 0, 0, c, s, 0, -s, c]; }, R2 = a => { const c = Math.cos(a), s = Math.sin(a); return [c, 0, -s, 0, 1, 0, s, 0, c]; }, R3 = a => { const c = Math.cos(a), s = Math.sin(a); return [c, s, 0, -s, c, 0, 0, 0, 1]; };
function mul(A, B) { const M = new Array(9); for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) M[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j]; return M; }
const tmulv = (M, v) => [M[0] * v[0] + M[3] * v[1] + M[6] * v[2], M[1] * v[0] + M[4] * v[1] + M[7] * v[2], M[2] * v[0] + M[5] * v[1] + M[8] * v[2]];
const mulv = (M, v) => [M[0] * v[0] + M[1] * v[1] + M[2] * v[2], M[3] * v[0] + M[4] * v[1] + M[5] * v[2], M[6] * v[0] + M[7] * v[1] + M[8] * v[2]];
function geodetic(p) { // Earth-fixed km -> lat, lon (deg), altitude
  const e2 = FL * (2 - FL), r = Math.hypot(p[0], p[1]); let la = Math.atan2(p[2], r * (1 - e2)), N = 0, h = 0;
  for (let i = 0; i < 6; i++) { N = RE / Math.sqrt(1 - e2 * Math.sin(la) ** 2); h = Math.abs(la) < 1 ? r / Math.cos(la) - N : p[2] / Math.sin(la) - N * (1 - e2); la = Math.atan2(p[2], r * (1 - e2 * N / (N + h))); }
  return [la / D2R, Math.atan2(p[1], p[0]) / D2R, h];
}

// ---------- forces ----------
const SOLID = [0, 0, 0, 5700, 1500, 0, 0, 0, 0, 0];
const PB = new Float64Array(30), SV = new Float64Array(3), POLE = [0, 0, 1];
// y is laid out x[n] y[n] z[n] vx[n] vy[n] vz[n]; every orbit in a batch shares the clock, so the planets are looked up once.
function deriv(eph, t, y, f, n) {
  eph.all(t, PB); eph.vel(0, t, SV, 0);
  const n2 = 2 * n, n3 = 3 * n, n4 = 4 * n, n5 = 5 * n;
  for (let i = 0; i < n; i++) {
    const x = y[i], yy = y[i + n], z = y[i + n2], vx = y[i + n3], vy = y[i + n4], vz = y[i + n5]; let ax = 0, ay = 0, az = 0;
    for (let b = 0; b < 10; b++) {
      const dx = PB[3 * b] - x, dy = PB[3 * b + 1] - yy, dz = PB[3 * b + 2] - z, r2 = dx * dx + dy * dy + dz * dz, r = Math.sqrt(r2), k = GM[b] / (r > SOLID[b] ? r2 * r : SOLID[b] * SOLID[b] * SOLID[b]); // inside a planet, gravity fades to zero at the center
      ax += k * dx; ay += k * dy; az += k * dz;
      if (b === 0) { // Einstein's correction for the Sun
        const ux = vx - SV[0], uy = vy - SV[1], uz = vz - SV[2], v2 = ux * ux + uy * uy + uz * uz, rv = -(dx * ux + dy * uy + dz * uz), g = GM[0] / (C * C * r2 * r), s = 4 * GM[0] / r - v2;
        ax += g * (-s * dx + 4 * rv * ux); ay += g * (-s * dy + 4 * rv * uy); az += g * (-s * dz + 4 * rv * uz);
      } else if (b === IE && r2 < 1e14 && r > SOLID[3]) { // Earth's bulge (pole of J2000 is close enough)
        const q = 1.5 * J2 * GM[IE] * RE * RE / (r2 * r2 * r), s = 5 * dz * dz / r2; ax -= q * dx * (s - 1); ay -= q * dy * (s - 1); az -= q * dz * (s - 3);
      }
    }
    f[i] = vx; f[i + n] = vy; f[i + n2] = vz; f[i + n3] = ax; f[i + n4] = ay; f[i + n5] = az;
  }
}

// ---------- Dormand-Prince 8(5,3) ----------
let T8; function setTableau(j) { T8 = j; }
class Integrator {
  constructor(eph, t, y, n = 1, tol = 1e-3) { // tol: position error allowed per step, km
    this.eph = eph; this.t = t; this.n = n; this.y = Float64Array.from(y); this.tol = tol; this.h = 0; const m = 6 * n;
    this.K = Array.from({ length: 13 }, () => new Float64Array(m)); this.w = new Float64Array(m); this.f = new Float64Array(m); deriv(eph, t, this.y, this.f, n); this.fresh = true;
  }
  // one step no longer than hmax, never past tEnd
  step(tEnd, hmax) {
    const { n, K, w, y, eph } = this, m = 6 * n, dir = tEnd >= this.t ? 1 : -1; let h = this.h || dir * 3600; h = dir * Math.min(Math.abs(h), hmax || 1e30);
    for (let tries = 0; tries < 40; tries++) {
      let last = false, use = h; if (dir * (this.t + h - tEnd) >= 0) { use = tEnd - this.t; last = true; }
      K[0].set(this.f);
      for (let s = 1; s < 12; s++) { const A = T8.A[s]; for (let i = 0; i < m; i++) { let q = 0; for (let j = 0; j < s; j++) { const a = A[j]; if (a) q += a * K[j][i]; } w[i] = y[i] + use * q; } deriv(eph, this.t + T8.C[s] * use, w, K[s], n); }
      for (let i = 0; i < m; i++) { let q = 0; for (let j = 0; j < 12; j++) { const b = T8.B[j]; if (b) q += b * K[j][i]; } w[i] = y[i] + use * q; }
      let worst = 0; const p = 3 * n; // error from positions, and from velocities over the step
      for (let i = 0; i < n; i++) { let e5 = 0, e3 = 0; for (let a = 0; a < 6; a++) { const q = i + a * n; let u = 0, v = 0; for (let j = 0; j < 12; j++) { u += T8.E5[j] * K[j][q]; v += T8.E3[j] * K[j][q]; } const sc = a < 3 ? 1 : Math.abs(use); u *= sc; v *= sc; e5 += u * u; e3 += v * v; } const e = e5 === 0 ? 0 : Math.abs(use) * e5 / Math.sqrt(e5 + 0.01 * e3); if (e > worst) worst = e; }
      const r = worst / this.tol, g = r === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * Math.pow(r, -1 / 8)));
      if (r <= 1) { this.t = last ? tEnd : this.t + use; this.y.set(w); deriv(eph, this.t, this.y, this.f, n); if (!last || Math.abs(use * g) > Math.abs(h)) this.h = use * g; else this.h = h; return use; }
      h = use * g;
    }
    throw new Error('step size underflow');
  }
  to(t) { while (this.t !== t) this.step(t); return this.y; }
}

// a path you can read at any moment (quintic Hermite between steps)
class Path {
  constructor(eph, t0, y0, tA, tB, hmax) {
    const L = [], one = (a, b) => { const I = new Integrator(eph, t0, y0, 1, 1e-4), R = []; while (I.t !== b) { I.step(b, this.cap(eph, I, hmax)); R.push([I.t, I.y.slice(), I.f.slice()]); } return R; };
    const I0 = new Integrator(eph, t0, y0); const mid = [[t0, I0.y.slice(), I0.f.slice()]];
    this.k = [...(tA < t0 ? one(t0, tA).reverse() : []), ...mid, ...(tB > t0 ? one(t0, tB) : [])];
  }
  cap(eph, I, hmax) { const e = this.tmp || (this.tmp = new Float64Array(3)); eph.pos(IE, I.t, e, 0); const r = Math.hypot(e[0] - I.y[0], e[1] - I.y[1], e[2] - I.y[2]); return Math.max(15, Math.min(hmax || DAY, 0.12 * Math.sqrt(r * r * r / GM[IE]))); }
  at(t, out) {
    const k = this.k; let a = 0, b = k.length - 1; if (b === 0) { for (let i = 0; i < 3; i++) out[i] = k[0][1][i] + (t - k[0][0]) * (k[0][1][3 + i] + (t - k[0][0]) / 2 * k[0][2][3 + i]); return out; }
    while (b - a > 1) { const m = (a + b) >> 1; if (k[m][0] <= t) a = m; else b = m; }
    const p = k[a], q = k[b], h = q[0] - p[0], s = (t - p[0]) / h, s2 = s * s, s3 = s2 * s, s4 = s3 * s, s5 = s4 * s;
    const h0 = 1 - 10 * s3 + 15 * s4 - 6 * s5, h1 = s - 6 * s3 + 8 * s4 - 3 * s5, h2 = (s2 - 3 * s3 + 3 * s4 - s5) / 2, h3 = (s3 - 2 * s4 + s5) / 2, h4 = -4 * s3 + 7 * s4 - 3 * s5, h5 = 10 * s3 - 15 * s4 + 6 * s5;
    for (let i = 0; i < 3; i++) out[i] = h0 * p[1][i] + h * h1 * p[1][3 + i] + h * h * h2 * p[2][3 + i] + h * h * h3 * q[2][3 + i] + h * h4 * q[1][3 + i] + h5 * q[1][i];
    return out;
  }
}

// ---------- telescopes ----------
// obs: {t, ra, dec (rad), sra, sdec (arcsec), st (s), site:[x,y,z] Earth-fixed km or space:[x,y,z] inertial from Earth}
function placeObs(eph, obs) {
  for (const o of obs) { if (o.R) continue; const e = new Float64Array(3); eph.pos(IE, o.t, e, 0); const s = o.space || tmulv(earthRot(o.t, o.dut1 || 0), o.site); o.R = [e[0] + s[0], e[1] + s[1], e[2] + s[2]]; }
  return obs;
}
const X = new Float64Array(3);
function sky(path, o, dt = 0) { // where the asteroid appears: light left it earlier
  let lt = 0, d = 0; for (let i = 0; i < 3; i++) { path.at(o.t + dt - lt, X); d = Math.hypot(X[0] - o.R[0], X[1] - o.R[1], X[2] - o.R[2]); const q = d / C; if (Math.abs(q - lt) < 1e-7) break; lt = q; }
  return [Math.atan2(X[1] - o.R[1], X[0] - o.R[0]), Math.asin((X[2] - o.R[2]) / d), d];
}
const wrap = a => a - 2 * Math.PI * Math.round(a / (2 * Math.PI));
// two whitened residuals; clock error of st seconds smears the measurement along the direction of motion
function whiten(o, a, b) { const L = o.L; return [L[0] * a, L[1] * a + L[2] * b]; }
function setWeights(path, obs) {
  for (const o of obs) { const p = sky(path, o), q = sky(path, o, 1), c = Math.cos(o.dec), ra = wrap(q[0] - p[0]) * c / AS, rd = (q[1] - p[1]) / AS, A = o.sra * o.sra + ra * ra * o.st * o.st, B = ra * rd * o.st * o.st, D = o.sdec * o.sdec + rd * rd * o.st * o.st; const g = Math.sqrt(o.w || 1); const l11 = Math.sqrt(A), l21 = B / l11, l22 = Math.sqrt(D - l21 * l21); o.L = [g / l11, -g * l21 / (l11 * l22), g / l22]; o.rate = Math.hypot(ra, rd); }
}
function residuals(path, obs, out) { let k = 0; for (const o of obs) { const p = sky(path, o); const a = wrap(o.ra - p[0]) * Math.cos(o.dec) / AS, b = (o.dec - p[1]) / AS, w = whiten(o, a, b); out[k++] = w[0]; out[k++] = w[1]; } return out; }

// ---------- least squares by Householder QR ----------
function lsq(J, r, m, n) { // J column-major m x n. returns dx, Rinv columns (covariance = Rinv Rinv^T), and predicted chi2 drop
  const A = J.slice(), b = r.slice(), sc = new Float64Array(n); for (let j = 0; j < n; j++) { let s = 0; for (let i = 0; i < m; i++) s += A[j * m + i] ** 2; sc[j] = Math.sqrt(s) || 1; for (let i = 0; i < m; i++) A[j * m + i] /= sc[j]; }
  const R = new Float64Array(n * n);
  for (let j = 0; j < n; j++) {
    let s = 0; for (let i = j; i < m; i++) s += A[j * m + i] ** 2; s = Math.sqrt(s); const al = A[j * m + j] > 0 ? -s : s, v0 = A[j * m + j] - al; let vv = v0 * v0; for (let i = j + 1; i < m; i++) vv += A[j * m + i] ** 2;
    const ap = (B, o) => { let q = v0 * B[o + j]; for (let i = j + 1; i < m; i++) q += A[j * m + i] * B[o + i]; q *= 2 / vv; B[o + j] -= q * v0; for (let i = j + 1; i < m; i++) B[o + i] -= q * A[j * m + i]; };
    if (vv > 0) { for (let k = j + 1; k < n; k++) ap(A, k * m); ap(b, 0); } R[j * n + j] = al; for (let k = j + 1; k < n; k++) R[j * n + k] = A[k * m + j];
  }
  const Ri = new Float64Array(n * n); for (let c = 0; c < n; c++) for (let i = c; i >= 0; i--) { let s = i === c ? 1 : 0; for (let k = i + 1; k <= c; k++) s -= R[i * n + k] * Ri[k * n + c]; Ri[i * n + c] = s / R[i * n + i]; }
  const dx = new Float64Array(n); for (let i = 0; i < n; i++) { for (let k = i; k < n; k++) dx[i] += Ri[i * n + k] * b[k]; dx[i] /= sc[i]; for (let k = 0; k < n; k++) Ri[i * n + k] /= sc[i]; }
  let drop = 0; for (let i = 0; i < n; i++) drop += b[i] * b[i]; return { dx, Ri, drop };
}
// symmetric eigen decomposition (Jacobi)
function eigen(S, n) { const A = S.slice(), V = new Float64Array(n * n); for (let i = 0; i < n; i++) V[i * n + i] = 1; for (let sw = 0; sw < 60; sw++) { let off = 0; for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) { const a = A[p * n + q]; off += a * a; if (Math.abs(a) < 1e-300) continue; const th = (A[q * n + q] - A[p * n + p]) / (2 * a), t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c; for (let k = 0; k < n; k++) { const x = A[k * n + p], y = A[k * n + q]; A[k * n + p] = c * x - s * y; A[k * n + q] = s * x + c * y; } for (let k = 0; k < n; k++) { const x = A[p * n + k], y = A[q * n + k]; A[p * n + k] = c * x - s * y; A[q * n + k] = s * x + c * y; const u = V[k * n + p], w = V[k * n + q]; V[k * n + p] = c * u - s * w; V[k * n + q] = s * u + c * w; } } if (off < 1e-26) break; } return { val: Array.from({ length: n }, (_, i) => A[i * n + i]), V }; }

// How far is each telescope's whole night from the orbit, in its own error bars? Nights that disagree count for less (Student-t weights).
function weighNights(path, obs, nu) {
  const N = new Map(); for (const o of obs) { o.w = 1; let q = N.get(o.night); if (!q) N.set(o.night, q = []); q.push(o); }
  setWeights(path, obs); let like = 0;
  for (const q of N.values()) { let a = 0, b = 0; const r = residuals(path, q, new Float64Array(2 * q.length)); for (let i = 0; i < q.length; i++) { a += r[2 * i]; b += r[2 * i + 1]; } const z2 = (a * a + b * b) / q.length, w = (nu + 2) / (nu + z2); for (const o of q) { o.w = w; o.z = Math.sqrt(z2); } like += (nu + 2) / 2 * Math.log(1 + z2 / nu); }
  setWeights(path, obs); return like;
}
// Fit an orbit: state y at time t0. Returns state, square root of the covariance (columns = independent one-sigma moves), path.
function fit(eph, obs, t0, y0, opt = {}) {
  placeObs(eph, obs); let y = Float64Array.from(y0); const tA = Math.min(t0, ...obs.map(o => o.t)) - 3000, tB = Math.max(t0, ...obs.map(o => o.t)) + 100, mk = q => new Path(eph, t0, q, tA, tB, opt.hmax), m = 2 * obs.length;
  let chi = Infinity, sol, res, dp = opt.dp || 100, dv = opt.dv || 1e-4, base = mk(y), calm = 0; const nu = opt.nu === undefined ? 4 : opt.nu, trust = (p, it) => nu && it > 1 ? weighNights(p, obs, nu) : setWeights(p, obs);
  const cost = p => { const r = residuals(p, obs, a); let c = 0; for (const x of r) c += x * x; return c; }, a = new Float64Array(m), b = new Float64Array(m);
  for (const o of obs) o.w = 1;
  for (let it = 0; it < (opt.iters || 40); it++) {
    trust(base, it); res = residuals(base, obs, new Float64Array(m)); let c = 0; for (const r of res) c += r * r;
    const J = new Float64Array(6 * m);
    for (let j = 0; j < 6; j++) { const h = j < 3 ? dp : dv, u = y.slice(), v = y.slice(); u[j] += h; v[j] -= h; residuals(mk(u), obs, a); residuals(mk(v), obs, b); for (let i = 0; i < m; i++) J[j * m + i] = (b[i] - a[i]) / (2 * h); }
    sol = lsq(J, res, m, 6); let f = 1, y1, p1; // back off if a full step makes things worse
    for (; f > 1e-3; f /= 2) { y1 = y.slice(); for (let j = 0; j < 6; j++) y1[j] += f * sol.dx[j]; p1 = mk(y1); chi = cost(p1); if (chi <= c * (1 + 1e-9) + 1e-6) break; }
    y = y1; base = p1; calm = sol.drop < 1e-5 ? calm + 1 : 0; if (it > 2 && calm) break;
  }
  return { t0, y, S: sol.Ri, chi, m, used: obs.length, path: base };
}
// weakest direction: the line along which the data allow the orbit to slide. In whitened units via plan(target map).
function propagate(eph, t0, y, t1, tol = 1e-3) { return new Integrator(eph, t0, y, 1, tol).to(t1); }

// ---------- passing Earth ----------
function hyper(rx, ry, rz, vx, vy, vz, gm) { // two-body closest approach from a state
  const r = Math.hypot(rx, ry, rz), v2 = vx * vx + vy * vy + vz * vz, hx = ry * vz - rz * vy, hy = rz * vx - rx * vz, hz = rx * vy - ry * vx, h2 = hx * hx + hy * hy + hz * hz, en = v2 / 2 - gm / r, vi2 = Math.max(2 * en, 1e-9), e = Math.sqrt(1 + 2 * en * h2 / (gm * gm)), rp = h2 / (gm * (1 + e)), b = Math.sqrt(h2 / vi2);
  // incoming asymptote direction and the miss vector B, perpendicular to it
  const ex = (vy * hz - vz * hy) / gm - rx / r, ey = (vz * hx - vx * hz) / gm - ry / r, ez = (vx * hy - vy * hx) / gm - rz / r, h = Math.sqrt(h2), qx = (hy * ez - hz * ey) / h, qy = (hz * ex - hx * ez) / h, qz = (hx * ey - hy * ex) / h; // q = h x e /h, |q| = e
  const ci = 1 / e, si = Math.sqrt(Math.max(0, 1 - ci * ci)), S = [ci * ex / e + si * qx / e, ci * ey / e + si * qy / e, ci * ez / e + si * qz / e];
  const B = [(S[1] * hz - S[2] * hy) / Math.sqrt(vi2), (S[2] * hx - S[0] * hz) / Math.sqrt(vi2), (S[0] * hy - S[1] * hx) / Math.sqrt(vi2)];
  return { rp, b, vinf: Math.sqrt(vi2), S, B, e };
}
// follow one orbit through an encounter. Integrates straight through the planet so the miss vector is smooth even for hits.
function encounter(eph, t0, y0, t1, tw) { // tw: start looking here
  const I = new Integrator(eph, t0, y0, 1, 1e-3), out = { earth: null, moon: null }, P = new Float64Array(3), V = new Float64Array(3), prev = [null, null];
  const best = [{ r: 1e30 }, { r: 1e30 }]; if (tw && tw > t0) { I.to(tw); I.tol = 1e-3; }
  while (I.t < t1) {
    const y = I.y; eph.pos(IE, I.t, P, 0); const re = Math.hypot(y[0] - P[0], y[1] - P[1], y[2] - P[2]); eph.pos(IM, I.t, P, 0); const rm = Math.hypot(y[0] - P[0], y[1] - P[1], y[2] - P[2]);
    // stop just before the closest point and use the exact two-body answer from there
    for (const [k, b, gm] of [[0, IE, GM[IE]], [1, IM, GM[IM]]]) { eph.pos(b, I.t, P, 0); eph.vel(b, I.t, V, 0); const d = [y[0] - P[0], y[1] - P[1], y[2] - P[2], y[3] - V[0], y[4] - V[1], y[5] - V[2]], r = Math.hypot(d[0], d[1], d[2]), rr = (d[0] * d[3] + d[1] * d[4] + d[2] * d[5]) / r; if (r < 1.02 * (k ? RM : RE) && best[k].r < 1e29) best[k].done = best[k].hit = true; if (best[k].hit) continue; if (r < best[k].r && (rr < 0 || best[k].r === 1e30 || !best[k].done)) { const hy = hyper(...d, gm); best[k] = { r, t: I.t, rr, ...hy, done: rr >= 0 }; } else best[k].done = true; }
    if (best[0].done && best[1].done && Math.min(re, rm) > 1.2e6) break;
    const vr = 15, lim = Math.max(20, 0.06 * Math.max(re, 2000) / vr), lm = Math.max(20, 0.06 * Math.max(rm, 800) / vr); I.step(t1, Math.min(lim, lm, DAY));
  }
  out.earth = best[0]; out.moon = best[1]; out.y = I.y; return out;
}
const captureRadius = (vinf, R = RE, gm = GM[IE]) => R * Math.sqrt(1 + 2 * gm / (R * vinf * vinf));
function rng(seed) { let a = seed >>> 0; const u = () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; const g = () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u()); return { u, g }; }

const API = { C, AU, DAY, RE, RM, D2R, AS, NAMES, GM, IE, IM, utcMs, tdbOf, msOf, Ephem, earthRot, mulv, tmulv, geodetic, deriv, setTableau, Integrator, Path, placeObs, sky, setWeights, residuals, lsq, eigen, fit, weighNights, propagate, hyper, encounter, captureRadius, rng, wrap };
if (typeof module !== 'undefined') module.exports = API; else root.Core = API;
})(typeof self !== 'undefined' ? self : this);
