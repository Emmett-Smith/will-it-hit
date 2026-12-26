# Will it hit?

In early 2025 the odds that asteroid 2024 YR4 would hit Earth climbed to 3.1%, then fell to nothing in days. This project rebuilds those odds from the raw telescope measurements, day by day, and shows them in 3D in your browser. The orbit fitting, flight physics and odds are written from scratch.

**[Open it](https://emmett-smith.github.io/will-it-hit/web/)**, or download and open [web/index.html](web/index.html). No install, works offline.

![4,000 possible asteroids reaching Earth on Dec 22, 2032](screenshots/peak.png)

Each dot is one asteroid that fits the measurements in hand that day. Pink ones hit.

Things to try: drag the date and watch the string shrink, switch to the Moon, press "Fly past", or take away a telescope. That last one refits every day's orbit live in your browser.

## Does it match NASA?

Mostly. While NASA's odds were above 0.05%, mine were typically within a factor of 1.4, using only measurements that had been sent in by that day.

| Sent in by | NASA | This project |
| --- | ---: | ---: |
| Jan 6 | 0.14% | 0.10% |
| Jan 22 | 0.52% | 0.72% |
| Jan 27 | 1.2% | 1.1% |
| Feb 6 | 2.3% | 2.0% |
| Feb 18 (NASA's peak) | 3.1% | 1.5% |
| Feb 20 | 0.27% | 0.05% |
| Feb 23 | 0.004% | 0.003% |
| Moon, June 3 | 4.3% | 4.1% |
| Final distance from Earth | 278,000 ± 2,200 km | 278,300 km |

The peak is the big gap. NASA weighs measurements by hand and had dropped about 25 of the ones I use. The odds are touchy: leaving out one telescope, the Nordic Optical Telescope, cuts my Feb 18 number from 1.5% to 0.47%.

## Does it work on asteroids that really hit?

Thirteen small asteroids have been spotted hours before they hit. I ran the same code on all of them with nothing changed.

| Asteroid | Measurements | Missed the real spot by | Clock off by |
| --- | ---: | ---: | ---: |
| 2008 TC3 | 883 | 5.4 km | 2 s |
| 2014 AA | 7 | 1,289 km | 34 min |
| 2018 LA | 17 | 28 km | 16 s |
| 2019 MO | 7 | 1,457 km | 21 min |
| 2022 EB5 | 176 | 6.4 km | 1 s |
| 2022 WJ1 | 51 | 9.6 km | 8 s |
| 2023 CX1 | 368 | 3.4 km | 0 s |
| 2024 BX1 | 328 | 2.6 km | 0 s |
| 2024 RW1 | 185 | 3.6 km | 0 s |
| 2024 UQ | 9 | 63 km | 80 s |
| 2024 XA1 | 79 | 2.9 km* | 0 s |
| 2026 JN4 | 6 | 1,238 km* | 3 min |
| 2026 RW1 | 42 | 2.4 km* | 0 s |

\* Compared with NASA's calculation, since there is no record of the fall itself.

The three big misses had only 6 or 7 measurements. The code knows: its own uncertainty there is thousands of kilometers.

![Predicted landing points near Lake Erie](screenshots/impacts.png)

## What the betting market missed

Polymarket ran bets on whether NASA's number would reach 3%, 4% or 5%. On Feb 15 NASA said 2.2%, and traders gave "3% or more" a 16% chance. NASA's own numbers implied about 57%. It happened three days later.

Honest odds have no drift: today's number is the average of where it goes next. A 2.2% that ends near 0% or 100% has to pass 3% on the way up most of the time.

This is one event, not proof of an edge. "5% or more" never happened, though the same math gave it 36% against the traders' 7%. The simulation also uses the real dates of later measurements, which nobody knew then.

![Prices against implied odds](screenshots/betting.png)

## How it works

1. **Data** (`data/`). 512 measurements of 2024 YR4 and about 2,160 of the thirteen impactors, from the Minor Planet Center. Each record's ID hides the moment it was sent in. `mpctime.py` decodes it, so each day can use only what was known.
2. **Find the orbit** (`odds.js`, `core.js`). Try hundreds of distances and speeds for the first night, keep the ones that fit, then refine by least squares.
3. **Weigh the telescopes.** Errors within one night lean the same way, so a night counts as a group. Nights that disagree with everyone else count for less.
4. **Fly it to 2032.** Gravity from the Sun, the Moon and eight planets, Earth's bulge, and Einstein's correction near the Sun, with an 8th-order integrator.
5. **Odds.** Uncertainty stretches the possible asteroids into a string millions of kilometers long and a few kilometers thick. The code finds where the string crosses Earth and adds up the share that Earth covers. In early January it crosses twice. Counting about 63,000 random asteroids over four dates gives the same answer within chance.

## Honest limits

- Two telescope-error settings were picked from a handful by checking which best forecast where 2024 YR4 turned out to be (`calibrate.js`), and I had seen NASA's curve by then. So the NASA match is not a blind test. The thirteen impacts are.
- An earlier version that threw out odd measurements instead of counting them less peaked at 1.7%.
- Other asteroids' gravity and sunlight pressure are left out. Checked against NASA's path over eight years, the total error stays under 20 km.
- The dots ride one shared string based on the Jan 20 measurements. Odds are worked out separately each day.
- Falling rocks are followed with no air drag.
- NASA's odds by date come from Wikipedia's table of archived JPL pages.

## Run it

```bash
node --test tests/test.js        # 10 tests, about 15 seconds
node impactors.js 2024BX1        # predict one real impact
node market.js                   # the betting comparison
for i in 0 1 2; do node build.js days $i 3 & done; wait; node build.js page   # rebuild the page's daily odds
```

Needs Node 18 or later and nothing else. `data/fetch.py`, `build-obs.py`, `build-eph.js`, `sentry.py` and `fetch_poly.py` rebuild the inputs from the public sources.

Measurements: Minor Planet Center. Planet positions, impact list: NASA/JPL. Images: NASA Blue Marble, NASA/LRO. Prices: Polymarket. Drawing: [three.js](https://threejs.org) (MIT). Font: Schibsted Grotesk (OFL). Built with AI assistance.
