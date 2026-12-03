"""
Space environment models: atmospheric density, Sun position, Earth shadow, beta angle.
"""
from __future__ import annotations

import numpy as np

from .constants import R_E

# Exponential atmosphere (Vallado, "Fundamentals of Astrodynamics", Table 8-4):
# base altitude [km], nominal density [kg/m^3], scale height [km]
_ATM = np.array([
    [0, 1.225, 7.249], [25, 3.899e-2, 6.349], [30, 1.774e-2, 6.682], [40, 3.972e-3, 7.554],
    [50, 1.057e-3, 8.382], [60, 3.206e-4, 7.714], [70, 8.770e-5, 6.549], [80, 1.905e-5, 5.799],
    [90, 3.396e-6, 5.382], [100, 5.297e-7, 5.877], [110, 9.661e-8, 7.263], [120, 2.438e-8, 9.473],
    [130, 8.484e-9, 12.636], [140, 3.845e-9, 16.149], [150, 2.070e-9, 22.523], [180, 5.464e-10, 29.740],
    [200, 2.789e-10, 37.105], [250, 7.248e-11, 45.546], [300, 2.418e-11, 53.628],
    [350, 9.518e-12, 53.298], [400, 3.725e-12, 58.515], [450, 1.585e-12, 60.828],
    [500, 6.967e-13, 63.822], [600, 1.454e-13, 71.835], [700, 3.614e-14, 88.667],
    [800, 1.170e-14, 124.64], [900, 5.245e-15, 181.05], [1000, 3.019e-15, 268.00]])


def density(h_m, scale: float = 1.0):
    """Atmospheric density [kg/m^3] at geometric height h_m, times a solar-activity scale factor."""
    h_km = np.atleast_1d(np.asarray(h_m, dtype=float)) / 1000.0
    idx = np.clip(np.searchsorted(_ATM[:, 0], h_km, side="right") - 1, 0, len(_ATM) - 1)
    rho = _ATM[idx, 1] * np.exp(-(h_km - _ATM[idx, 0]) / _ATM[idx, 2])
    out = scale * rho
    return out if np.ndim(h_m) else float(out[0])


def sun_unit_vector(jd) -> np.ndarray:
    """Unit vector Earth -> Sun in ECI (Astronomical Almanac low-precision model, ~0.01 deg)."""
    n = np.asarray(jd, dtype=float) - 2451545.0
    L = np.radians(np.mod(280.460 + 0.9856474 * n, 360.0))
    g = np.radians(np.mod(357.528 + 0.9856003 * n, 360.0))
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
    eps = np.radians(23.439 - 4.0e-7 * n)
    return np.stack([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)], axis=-1)


def in_shadow(r_eci: np.ndarray, s_hat: np.ndarray) -> np.ndarray:
    """Cylindrical Earth-shadow model: True where the spacecraft is eclipsed."""
    proj = np.sum(r_eci * s_hat, axis=1)
    perp = np.linalg.norm(r_eci - proj[:, None] * s_hat, axis=1)
    return (proj < 0.0) & (perp < R_E)


def beta_angle_deg(raan_rad, inc_rad, s_hat) -> np.ndarray:
    """Angle between the orbit plane and the Sun direction [deg]."""
    h_hat = np.stack([np.sin(inc_rad) * np.sin(raan_rad),
                      -np.sin(inc_rad) * np.cos(raan_rad),
                      np.cos(inc_rad) * np.ones_like(raan_rad)], axis=-1)
    return np.degrees(np.arcsin(np.clip(np.sum(h_hat * s_hat, axis=-1), -1.0, 1.0)))


def eclipse_fraction_circular(beta_deg, altitude_m: float) -> np.ndarray:
    """Analytic eclipse fraction of a circular orbit for a given beta angle (cylindrical shadow)."""
    beta = np.radians(np.asarray(beta_deg, dtype=float))
    r = R_E + altitude_m
    beta_star = np.arcsin(R_E / r)
    frac = np.zeros_like(beta)
    m = np.abs(beta) < beta_star
    frac[m] = np.arccos(np.sqrt(altitude_m ** 2 + 2 * R_E * altitude_m) / (r * np.cos(beta[m]))) / np.pi
    return frac
