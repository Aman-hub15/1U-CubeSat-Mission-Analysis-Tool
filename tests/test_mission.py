"""
Verification tests for the mission-analysis package.  Run:  python tests/test_mission.py
Each test compares the code against an independent analytic result.
"""
import datetime as dt
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mission import environment as env, frames, link, orbit, passes   # noqa: E402
from mission.constants import MU_E, R_E                                # noqa: E402

SC = orbit.Spacecraft(1.33, 0.01, 2.2)
results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def test_two_body_energy():
    a = R_E + 420e3
    r0, v0 = orbit.elements_to_state(a, 0.0, 51.63, 0, 0, 0)
    t, R, V = orbit.propagate(r0, v0, 86400, 10, SC, include_j2=False, include_drag=False)
    E = 0.5 * np.sum(V ** 2, 1) - MU_E / np.linalg.norm(R, axis=1)
    drift = abs(E[-1] / E[0] - 1)
    check("Two-body energy conserved over 1 day (RK4, 10 s)", drift < 1e-9, f"relative drift {drift:.1e}")


def test_period():
    a = R_E + 420e3
    T = 2 * np.pi * np.sqrt(a ** 3 / MU_E)
    r0, v0 = orbit.elements_to_state(a, 0.0, 51.63, 0, 0, 0)
    t, R, V = orbit.propagate(r0, v0, T, T / 2000, SC, include_j2=False, include_drag=False)
    err = np.linalg.norm(R[-1] - R[0])
    check("Kepler period closes the orbit", err < 1.0, f"position error after one period {err:.3f} m")


def test_j2_raan_drift():
    a = R_E + 420e3
    r0, v0 = orbit.elements_to_state(a, 0.0, 51.63, 0, 0, 0)
    days = 3
    t, R, V = orbit.propagate(r0, v0, days * 86400, 10, SC, include_j2=True, include_drag=False)
    h = np.cross(R, V)
    raan = np.unwrap(np.arctan2(h[:, 0], -h[:, 1]))
    rate_num = np.polyfit(t, raan, 1)[0]
    rate_ana = orbit.raan_drift_rate(a, 0.0, 51.63)
    err = abs(rate_num / rate_ana - 1)
    check("J2 RAAN drift matches the secular formula", err < 0.01,
          f"numerical {np.degrees(rate_num) * 86400:.3f} vs analytic {np.degrees(rate_ana) * 86400:.3f} deg/day")


def test_gmst_j2000():
    g = np.degrees(frames.gmst(2451545.0))
    check("GMST at J2000.0 = 280.46061837 deg", abs(g - 280.46061837) < 1e-8, f"{g:.8f} deg")


def test_geodetic_roundtrip():
    p = frames.geodetic_to_ecef(22.52, 75.92, 550.0)
    lat, lon, h = frames.ecef_to_geodetic(p[None, :])
    ok = abs(lat[0] - 22.52) < 1e-9 and abs(lon[0] - 75.92) < 1e-9 and abs(h[0] - 550) < 1e-4
    check("Geodetic -> ECEF -> geodetic round trip", ok, f"{lat[0]:.10f}, {lon[0]:.10f}, {h[0]:.6f} m")


def test_zenith_pass():
    # satellite straight above the station: elevation 90 deg, range = height difference
    site_alt = 0.0
    sat = frames.geodetic_to_ecef(22.52, 75.92, 420e3)[None, :]
    az, el, rng = frames.topocentric(sat, 22.52, 75.92, site_alt)
    check("Elevation of a satellite at zenith", abs(el[0] - 90) < 1e-6 and abs(rng[0] - 420e3) < 1e-3,
          f"el {el[0]:.6f} deg, range {rng[0] / 1e3:.6f} km")


def test_slant_range():
    d90 = passes.slant_range_m(90.0, 420e3)
    d0 = passes.slant_range_m(0.0, 420e3)
    d0_ana = np.sqrt((R_E + 420e3) ** 2 - R_E ** 2)
    check("Slant range at zenith and horizon", abs(d90 - 420e3) < 1e-6 and abs(d0 - d0_ana) < 1e-6,
          f"{d90 / 1e3:.1f} km, {d0 / 1e3:.1f} km")


def test_fspl():
    v = link.fspl_db(1000e3, 437e6)
    ana = 20 * np.log10(4 * np.pi * 1e6 * 437e6 / 299792458.0)
    check("Free-space path loss 437 MHz, 1000 km", abs(v - ana) < 1e-9 and abs(v - 145.25) < 0.02, f"{v:.2f} dB")


def test_eclipse_fraction():
    # beta = 0 by construction: Sun in the orbit plane (equatorial orbit, Sun along +X)
    a = R_E + 420e3
    r0, v0 = orbit.elements_to_state(a, 0.0, 0.0, 0, 0, 0)
    T = 2 * np.pi * np.sqrt(a ** 3 / MU_E)
    t, R, V = orbit.propagate(r0, v0, T, 1.0, SC, include_j2=False, include_drag=False)
    s = np.tile([1.0, 0.0, 0.0], (len(t), 1))
    num = env.in_shadow(R, s)[:-1].mean()
    ana = env.eclipse_fraction_circular(np.array([0.0]), 420e3)[0]
    check("Eclipse fraction at beta = 0 (numerical vs analytic)", abs(num - ana) < 1e-3,
          f"{num:.4f} vs {ana:.4f} ({ana * T / 60:.1f} min)")


def test_decay_rate():
    # initial da/dt of the lifetime model equals the drag formula
    a = R_E + 420e3
    rho = env.density(420e3)
    dadt = rho * SC.ballistic * np.sqrt(MU_E * a)
    d, alt = orbit.orbital_lifetime(420e3, SC, 1.0)
    rate_model = (alt[0] - alt[1]) / ((d[1] - d[0]) * 86400)
    check("Lifetime model initial decay rate", abs(rate_model / dadt - 1) < 0.02,
          f"{rate_model * 86400:.1f} vs {dadt * 86400:.1f} m/day")


if __name__ == "__main__":
    for fn in [test_two_body_energy, test_period, test_j2_raan_drift, test_gmst_j2000, test_geodetic_roundtrip,
               test_zenith_pass, test_slant_range, test_fspl, test_eclipse_fraction, test_decay_rate]:
        fn()
    print(f"\n{sum(results)}/{len(results)} tests passed")
    sys.exit(0 if all(results) else 1)
