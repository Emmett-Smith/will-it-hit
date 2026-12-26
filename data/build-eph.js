// Turn JPL Horizons tables into short Chebyshev series, and measure the error on rows left out of the fit.
const fs = require('fs'), path = require('path'), C = require('../core.js'), R = path.join(__dirname, 'raw');
const ID = [10, 1, 2, 399, 301, 4, 5, 6, 7, 8], CFG = { 10: [64, 9], 1: [16, 11], 2: [32, 11], 399: [8, 10], 301: [8, 14], 4: [32, 11], 5: [128, 7], 6: [128, 7], 7: [128, 7], 8: [128, 7] };
const CFGs = { 10: [8, 5], 1: [8, 7], 2: [8, 7], 399: [4, 8], 301: [4, 10], 4: [8, 7], 5: [8, 5], 6: [8, 5], 7: [8, 5], 8: [8, 5] };
function read(f) { const s = fs.readFileSync(f, 'utf8').split('$$SOE')[1].split('$$EOE')[0].trim().split('\n'); return s.map(l => { const c = l.split(','); return [(parseFloat(c[0]) - 2451545) * 86400, ...c.slice(2, 8).map(Number)]; }); }
function build(tag, cfgs) {
  const all = ID.map(b => read(`${R}/hz_${b}_${tag}.txt`)), t0 = all[0][0][0], t1 = Math.min(...all.map(r => r[r.length - 1][0])), bodies = [], err = [];
  ID.forEach((b, bi) => {
    const rows = all[bi], [sd, deg0] = cfgs[b], seg = sd * 86400, n = Math.max(1, Math.ceil((t1 - t0) / seg - 1e-9)), data = new Float64Array(n * 3 * (deg0 + 1)); let worst = 0, wv = 0;
    for (let k = 0; k < n; k++) {
      const a = t0 + k * seg, rs = rows.filter(r => r[0] >= a - 1 && r[0] <= a + seg + 1), hold = rs.length > 14 ? rs.filter((_, i) => i % 4 === 2) : [], use = rs.filter(r => !hold.includes(r)), deg = Math.min(deg0, 2 * use.length - 1), d = deg + 1, m = 2 * use.length;
      const J = new Float64Array(m * d), rhs = [0, 1, 2].map(() => new Float64Array(m)), T = [], U = [];
      use.forEach((r, i) => { const x = 2 * (r[0] - a) / seg - 1; T[0] = 1; T[1] = x; U[0] = 1; U[1] = 2 * x; for (let j = 2; j < d; j++) { T[j] = 2 * x * T[j - 1] - T[j - 2]; U[j] = 2 * x * U[j - 1] - U[j - 2]; } const w = seg / 2 / 4; for (let j = 0; j < d; j++) { J[j * m + i] = T[j]; J[j * m + i + use.length] = j ? j * U[j - 1] / 4 : 0; } for (let q = 0; q < 3; q++) { rhs[q][i] = r[1 + q]; rhs[q][i + use.length] = r[4 + q] * w; } });
      // when segments hang past the last row, extrapolation is never used: t1 stops there
      if (m >= d) for (let q = 0; q < 3; q++) { const mean = rhs[q][0]; for (let i = 0; i < use.length; i++) rhs[q][i] -= mean; const s = C.lsq(J, rhs[q], m, d); for (let j = 0; j < d; j++) data[(k * 3 + q) * (deg0 + 1) + j] = s.dx[j] + (j ? 0 : mean); }
      const E = new C.Ephem({ t0: a, bodies: [{ seg, deg: deg0, n: 1, data: data.slice(k * 3 * (deg0 + 1), (k + 1) * 3 * (deg0 + 1)) }] }), o = [0, 0, 0]; for (const r of (hold.length ? hold : rs)) { E.pos(0, r[0], o, 0); worst = Math.max(worst, Math.hypot(o[0] - r[1], o[1] - r[2], o[2] - r[3])); E.vel(0, r[0], o, 0); wv = Math.max(wv, Math.hypot(o[0] - r[4], o[1] - r[5], o[2] - r[6])); }
    }
    bodies.push({ seg, deg: deg0, n, b64: Buffer.from(data.buffer).toString('base64') }); err.push(`${C.NAMES[bi]} ${(worst * 1000).toFixed(1)}m`);
  });
  console.log(tag, err.join('  ')); return { t0, t1, bodies };
}
const out = { main: build('main', CFG) }; for (const f of fs.readdirSync(R).filter(f => /^hz_10_/.test(f) && !/main/.test(f))) { const t = f.slice(6, -4); out[t] = build(t, CFGs); }
fs.writeFileSync(path.join(__dirname, 'eph.json'), JSON.stringify(out)); console.log('size', fs.statSync(path.join(__dirname, 'eph.json')).size);
