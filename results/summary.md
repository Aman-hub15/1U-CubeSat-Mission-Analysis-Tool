# Mission analysis: 1U CubeSat demonstration mission

Epoch 2028-03-21 00:00 UTC, 7 days propagated with J2 and drag (RK4, 10 s step).

## 1. Orbit

| Quantity | Value |
|---|---|
| Altitude / inclination | 420 km / 51.63° |
| Orbital period | 92.97 min (15.49 orbits/day) |
| Orbital velocity | 7.657 km/s |
| J2 RAAN drift | -4.948 °/day |
| Mean-altitude change over 7 days (drag) | -1.46 km (-208 m/day) |
| Max latitude of ground track | 51.77° |

## 2. Ground-station passes (IIT Indore (approx.), elevation ≥ 10°)

| Quantity | Value |
|---|---|
| Passes in 7 days | 20 (2.9 per day) |
| Pass duration (min / mean / max) | 2.6 / 5.4 / 6.7 min |
| Max elevation (mean / best) | 35° / 86° |
| Contact time | 15.5 min/day |
| Downlink capacity at 9600 bit/s, 70% efficiency | 0.78 MB/day |
| Data generated (payload + housekeeping) | 0.50 MB/day → OK (1.6x) |

Full list: `passes.csv`.

## 3. Eclipses and beta angle

| Quantity | Value |
|---|---|
| Beta angle at epoch | -0.4° |
| Eclipse fraction in simulated week (numerical) | 38.2% (max eclipse 36.2 min) |
| Beta angle range over one year | -74° to 74° |
| Eclipse fraction over one year | 0.0% to 38.8% (longest eclipse 36.0 min) |
| Days per year with no eclipse | 9 |

## 4. Power (nadir attitude, 5 faces with cells, 10 Wh battery)

| Load | Power [W] | Duty | Average [W] |
|---|---|---|---|
| On-board computer | 0.40 | 100% | 0.40 |
| EPS quiescent | 0.15 | 100% | 0.15 |
| ADCS (magnetorquers + IMU, nominal) | 0.30 | 100% | 0.30 |
| Radio receiver | 0.25 | 100% | 0.25 |
| Payload | 0.50 | 30% | 0.15 |
| Transmitter (during passes only) | 3.00 | 1.1% | 0.032 |

| Quantity | Value |
|---|---|
| Orbit-average generation (simulated week) | 1.74 W (min orbit 1.49 W) |
| Orbit-average load | 1.28 W |
| Energy balance per orbit | +0.71 Wh (positive) |
| Orbit-average generation over one year (scan every 2 days) | 1.42 – 2.52 W; worst case covers the load (margin +11 %) |
| Maximum battery depth of discharge | 11.3% (limit 30%: OK) |

## 5. Orbital lifetime (drag decay from 420 km, ballistic coefficient m/(Cd·A) = 60 kg/m²)

| Atmosphere case | Lifetime |
|---|---|
| low solar activity (x0.5) | 546 days (1.50 years) |
| mean (x1) | 273 days (0.75 years) |
| high solar activity (x3) | 91 days (0.25 years) |

All cases are far below the 25-year debris-mitigation guideline.

## 6. Link budgets

**downlink_uhf** (437.0 MHz, 9600 bit/s, 1 W)

| Term | At 10° elevation (1493 km) | At zenith (420 km) |
|---|---|---|
| P_tx [dBW] | 0.0 | 0.0 |
| EIRP [dBW] | -1.0 | -1.0 |
| Free-space path loss [dB] | 148.7 | 137.7 |
| Atm + pol + pointing losses [dB] | 4.5 | 4.5 |
| Rx gain - line loss [dB] | 12.5 | 12.5 |
| Noise density kT [dBW/Hz] | -200.8 | -200.8 |
| C/N0 [dB-Hz] | 59.1 | 70.1 |
| Data rate [dB-bit/s] | 39.8 | 39.8 |
| Eb/N0 [dB] | 19.3 | 30.3 |
| Required Eb/N0 + impl. loss [dB] | 11.6 | 11.6 |
| Margin [dB] | 7.7 | 18.7 |

Worst-case margin: **7.7 dB** (OK, ≥ 3 dB).

**uplink_vhf** (145.9 MHz, 1200 bit/s, 50 W)

| Term | At 10° elevation (1493 km) | At zenith (420 km) |
|---|---|---|
| P_tx [dBW] | 17.0 | 17.0 |
| EIRP [dBW] | 27.5 | 27.5 |
| Free-space path loss [dB] | 139.2 | 128.2 |
| Atm + pol + pointing losses [dB] | 4.5 | 4.5 |
| Rx gain - line loss [dB] | -1.0 | -1.0 |
| Noise density kT [dBW/Hz] | -196.8 | -196.8 |
| C/N0 [dB-Hz] | 79.6 | 90.6 |
| Data rate [dB-bit/s] | 30.8 | 30.8 |
| Eb/N0 [dB] | 48.8 | 59.8 |
| Required Eb/N0 + impl. loss [dB] | 11.6 | 11.6 |
| Margin [dB] | 37.2 | 48.2 |

Worst-case margin: **37.2 dB** (OK, ≥ 3 dB).

## 7. Mass budget

| Item | Mass [g] | Maturity margin | With margin [g] |
|---|---|---|---|
| Structure (1U frame) | 150 | 5% | 158 |
| Solar panels (5 faces) | 150 | 5% | 158 |
| EPS board + battery | 200 | 5% | 210 |
| On-board computer | 70 | 5% | 74 |
| UHF/VHF transceiver | 90 | 5% | 94 |
| Antenna deployer | 60 | 10% | 66 |
| ADCS: 3 PCB magnetorquers, drivers, IMU | 120 | 20% | 144 |
| Payload | 150 | 20% | 180 |
| Harness and fasteners | 40 | 20% | 48 |
| **Total** | **1030** | | **1131** |

Limit 2.00 kg → system margin 43% (target ≥ 20%: OK).
The propagation and lifetime use 1.33 kg; update `spacecraft.mass_kg` if the budget changes.

## Figures

`ground_track.png`, `elevation_passes.png`, `beta_eclipse_year.png`, `power_soc.png`, `power_over_year.png`, `lifetime.png`, `link_margin.png`
