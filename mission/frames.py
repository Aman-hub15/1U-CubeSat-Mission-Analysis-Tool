"""
Time and reference-frame utilities.

ECI  : Earth-centred inertial (mean equator/equinox of date, IAU-82 GMST rotation)
ECEF : Earth-centred Earth-fixed (rotates with the Earth)
Geodetic latitude/longitude/height on the WGS-84 ellipsoid.
Topocentric azimuth/elevation/range as seen from a ground station.
"""
from __future__ import annotations

import datetime as dt

import numpy as np

from .constants import F_E, OMEGA_E, R_E

E2 = F_E * (2.0 - F_E)          # first eccentricity squared


def julian_date(t: dt.datetime) -> float:
    """Julian date of a naive UTC datetime."""
    j2000 = dt.datetime(2000, 1, 1, 12, 0, 0)
    return 2451545.0 + (t - j2000).total_seconds() / 86400.0


def gmst(jd) -> np.ndarray:
    """Greenwich mean sidereal angle [rad] (IAU 1982), vectorised over jd."""
    d = np.asarray(jd, dtype=float) - 2451545.0
    T = d / 36525.0
    deg = 280.46061837 + 360.98564736629 * d + 0.000387933 * T ** 2 - T ** 3 / 38710000.0
    return np.deg2rad(np.mod(deg, 360.0))


def eci_to_ecef(r_eci: np.ndarray, theta: np.ndarray) -> np.ndarray:
    """Rotate ECI vectors (N,3) into ECEF using the Greenwich angle theta (N,)."""
    c, s = np.cos(theta), np.sin(theta)
    x, y, z = r_eci[:, 0], r_eci[:, 1], r_eci[:, 2]
    return np.stack([c * x + s * y, -s * x + c * y, z], axis=1)


def ecef_to_geodetic(r_ecef: np.ndarray):
    """ECEF (N,3) [m] -> geodetic latitude [deg], longitude [deg], height [m] (Bowring, 3 iterations)."""
    x, y, z = r_ecef[:, 0], r_ecef[:, 1], r_ecef[:, 2]
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1.0 - E2))
    for _ in range(3):
        n = R_E / np.sqrt(1.0 - E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1.0 - E2 * n / (n + h)))
    n = R_E / np.sqrt(1.0 - E2 * np.sin(lat) ** 2)
    h = p / np.cos(lat) - n
    return np.degrees(lat), np.degrees(lon), h


def geodetic_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> np.ndarray:
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    n = R_E / np.sqrt(1.0 - E2 * np.sin(lat) ** 2)
    return np.array([(n + h_m) * np.cos(lat) * np.cos(lon),
                     (n + h_m) * np.cos(lat) * np.sin(lon),
                     (n * (1.0 - E2) + h_m) * np.sin(lat)])


def topocentric(r_ecef: np.ndarray, lat_deg: float, lon_deg: float, h_m: float):
    """Azimuth [deg], elevation [deg] and slant range [m] of ECEF points (N,3) seen from a station."""
    site = geodetic_to_ecef(lat_deg, lon_deg, h_m)
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    rho = r_ecef - site
    # ECEF -> East-North-Up
    e = -np.sin(lon) * rho[:, 0] + np.cos(lon) * rho[:, 1]
    n = (-np.sin(lat) * np.cos(lon) * rho[:, 0] - np.sin(lat) * np.sin(lon) * rho[:, 1]
         + np.cos(lat) * rho[:, 2])
    u = (np.cos(lat) * np.cos(lon) * rho[:, 0] + np.cos(lat) * np.sin(lon) * rho[:, 1]
         + np.sin(lat) * rho[:, 2])
    rng = np.sqrt(e ** 2 + n ** 2 + u ** 2)
    el = np.degrees(np.arcsin(u / rng))
    az = np.mod(np.degrees(np.arctan2(e, n)), 360.0)
    return az, el, rng


def earth_rotation_vector() -> np.ndarray:
    return np.array([0.0, 0.0, OMEGA_E])
