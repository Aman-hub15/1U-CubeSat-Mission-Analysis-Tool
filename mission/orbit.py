"""
Orbit propagation (Cowell's method) and orbital-lifetime estimation.

Equations of motion in ECI:
    r'' = -mu r / |r|^3  +  a_J2  +  a_drag
    a_J2   = -(3/2) J2 mu R^2 / r^5 * [x(1-5z^2/r^2), y(1-5z^2/r^2), z(3-5z^2/r^2)]
    a_drag = -(1/2) rho (Cd A / m) |v_rel| v_rel,   v_rel = v - omega_E x r
Integrated with fixed-step 4th-order Runge-Kutta.

Lifetime: for a near-circular orbit the drag-averaged decay of the semi-major axis is
    da/dt = -rho(h) (Cd A / m) sqrt(mu a)
integrated with an adaptive step until the altitude reaches the re-entry threshold.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import J2, MU_E, OMEGA_E, R_E, SECONDS_PER_DAY, DAYS_PER_YEAR
from .environment import density

_W = np.array([0.0, 0.0, OMEGA_E])


@dataclass
class Spacecraft:
    mass_kg: float
    drag_area_m2: float
    cd: float

    @property
    def ballistic(self) -> float:
        """Cd A / m [m^2/kg]."""
        return self.cd * self.drag_area_m2 / self.mass_kg


def elements_to_state(a, e, inc_deg, raan_deg, argp_deg, nu_deg):
    """Classical orbital elements -> ECI position [m] and velocity [m/s]."""
    inc, raan, argp, nu = np.radians([inc_deg, raan_deg, argp_deg, nu_deg])
    p = a * (1.0 - e ** 2)
    r_pf = p / (1.0 + e * np.cos(nu)) * np.array([np.cos(nu), np.sin(nu), 0.0])
    v_pf = np.sqrt(MU_E / p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
    cO, sO, ci, si, cw, sw = np.cos(raan), np.sin(raan), np.cos(inc), np.sin(inc), np.cos(argp), np.sin(argp)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                  [sw * si, cw * si, ci]])
    return R @ r_pf, R @ v_pf


def acceleration(r, v, sc: Spacecraft, include_j2=True, include_drag=True, density_scale=1.0):
    rn = np.linalg.norm(r)
    a = -MU_E * r / rn ** 3
    if include_j2:
        z2 = (r[2] / rn) ** 2
        k = -1.5 * J2 * MU_E * R_E ** 2 / rn ** 5
        a = a + k * np.array([r[0] * (1 - 5 * z2), r[1] * (1 - 5 * z2), r[2] * (3 - 5 * z2)])
    if include_drag:
        v_rel = v - np.cross(_W, r)
        rho = density(rn - R_E, density_scale)
        a = a - 0.5 * rho * sc.ballistic * np.linalg.norm(v_rel) * v_rel
    return a


def propagate(r0, v0, duration_s, dt_s, sc: Spacecraft, include_j2=True, include_drag=True,
              density_scale=1.0):
    """RK4 propagation. Returns times (N,), positions (N,3), velocities (N,3); t[0] = 0."""
    n = int(np.floor(duration_s / dt_s)) + 1
    t = np.arange(n) * dt_s
    R = np.empty((n, 3))
    V = np.empty((n, 3))
    r, v = np.array(r0, float), np.array(v0, float)
    R[0], V[0] = r, v

    def f(rr, vv):
        return vv, acceleration(rr, vv, sc, include_j2, include_drag, density_scale)

    h = dt_s
    for k in range(1, n):
        k1r, k1v = f(r, v)
        k2r, k2v = f(r + 0.5 * h * k1r, v + 0.5 * h * k1v)
        k3r, k3v = f(r + 0.5 * h * k2r, v + 0.5 * h * k2v)
        k4r, k4v = f(r + h * k3r, v + h * k3v)
        r = r + h / 6.0 * (k1r + 2 * k2r + 2 * k3r + k4r)
        v = v + h / 6.0 * (k1v + 2 * k2v + 2 * k3v + k4v)
        R[k], V[k] = r, v
    return t, R, V


def raan_drift_rate(a, e, inc_deg) -> float:
    """Secular J2 RAAN drift [rad/s]."""
    n = np.sqrt(MU_E / a ** 3)
    p = a * (1 - e ** 2)
    return -1.5 * n * J2 * (R_E / p) ** 2 * np.cos(np.radians(inc_deg))


def orbital_lifetime(alt0_m, sc: Spacecraft, density_scale=1.0, reentry_alt_m=120e3,
                     max_years=50.0):
    """Altitude history of a decaying circular orbit. Returns (days, altitude_m)."""
    a = R_E + alt0_m
    t = 0.0
    days, alts = [0.0], [alt0_m]
    t_max = max_years * DAYS_PER_YEAR * SECONDS_PER_DAY
    while a - R_E > reentry_alt_m and t < t_max:
        h = a - R_E
        dadt = -density(h, density_scale) * sc.ballistic * np.sqrt(MU_E * a)
        # step: lose at most 0.5 km (or 0.2 % of height above re-entry) per step, max 5 days
        dt = min(5.0 * SECONDS_PER_DAY, max(60.0, min(500.0, 0.002 * (h - reentry_alt_m) + 50.0) / -dadt))
        # midpoint (RK2) step
        a_mid = a + 0.5 * dt * dadt
        dadt_mid = -density(a_mid - R_E, density_scale) * sc.ballistic * np.sqrt(MU_E * a_mid)
        a += dt * dadt_mid
        t += dt
        days.append(t / SECONDS_PER_DAY)
        alts.append(a - R_E)
    return np.array(days), np.array(alts)
