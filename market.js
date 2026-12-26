// "Will NASA say 3% or more?" People bet on that while it was happening. What did NASA's own numbers imply?
// The odds are a fair game: today's odds are the average of tomorrow's. So they can only fall to zero if they often climb first.
// Simulate it: the true miss distance is drawn from today's bell curve, new measurements shrink the bell on NASA's schedule, and the center wanders accordingly.
const C = require('./core.js'), S = require('./data/sentry.json').filter(r => r.pct && r.sig3), P = require('./data/raw/poly_prices.json');
const Rc = 8343, OFF = 2017, W = 2 * Math.sqrt(Rc * Rc - OFF * OFF), phi = x => Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI), day = r => Date.parse(r.date.replace(/-/g, ' ') + ' 17:00 UTC') / 1000;
const { erf } = require('./odds.js'), odds = (m, s) => 0.5 * (erf((m + W / 2) / s / Math.SQRT2) - erf((m - W / 2) / s / Math.SQRT2));
function reach(i, level, n = 40000, seed = 1) { // chance NASA's published odds ever get to `level`, starting from solution i
  const r = C.rng(seed), s0 = S[i].sig3 / 3, top = odds(0, s0), p0 = Math.min(S[i].pct / 100, top); let lo = 0, hi = 8 * s0; for (let k = 0; k < 60; k++) { const m = (lo + hi) / 2; if (odds(m, s0) > p0) lo = m; else hi = m; } const m0 = (lo + hi) / 2;
  const sig = [s0]; for (let k = i + 1; k < S.length; k++) sig.push(Math.min(sig[sig.length - 1], S[k].sig3 / 3)); let hit = 0;
  for (let q = 0; q < n; q++) { let m = m0; for (let k = 1; k < sig.length; k++) { m += r.g() * Math.sqrt(Math.max(0, sig[k - 1] ** 2 - sig[k] ** 2)); if (Math.round(1000 * odds(m, sig[k])) / 1000 >= level) { hit++; break; } } }
  return hit / n;
}
module.exports = { reach, S, day };
if (require.main === module) {
  const out = []; for (const lv of ['3', '4', '5']) for (const [t, price] of P[lv].price) { let i = -1; S.forEach((r, k) => { if (day(r) <= t) i = k; }); if (i < 0 || t > Date.parse('2025-02-24') / 1000 || price >= .99) continue; if (new Date(t * 1000).getUTCHours() !== 0 && lv !== '4') continue; const p = reach(i, +lv / 100); out.push({ lv: +lv, t, price, nasa: S[i].pct, model: +p.toFixed(3) }); console.log(lv + '%', new Date(t * 1000).toISOString().slice(0, 13), 'NASA says', S[i].pct, '| market', price, '| implied', p.toFixed(2), '| simple cap', Math.min(1, S[i].pct / lv).toFixed(2)); }
  require('fs').writeFileSync(__dirname + '/data/market.json', JSON.stringify(out));
}
