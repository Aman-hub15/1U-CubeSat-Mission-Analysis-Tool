"""
Ground-station visibility: pass detection, contact time and downlink data volume.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import R_E


@dataclass
class Pass:
    aos_s: float          # acquisition of signal [s from epoch]
    los_s: float          # loss of signal [s from epoch]
    max_el_deg: float
    t_max_el_s: float
    aos_az_deg: float
    los_az_deg: float

    @property
    def duration_s(self) -> float:
        return self.los_s - self.aos_s


def _crossing(t0, t1, y0, y1, level):
    """Linear interpolation of the time where y crosses level between two samples."""
    return t0 + (level - y0) * (t1 - t0) / (y1 - y0)


def find_passes(t, el_deg, az_deg, min_el_deg) -> list[Pass]:
    """Passes above min_el_deg, with AOS/LOS interpolated between samples."""
    above = el_deg >= min_el_deg
    passes = []
    k = 0
    n = len(t)
    while k < n:
        if not above[k]:
            k += 1
            continue
        start = k
        while k < n and above[k]:
            k += 1
        end = k - 1
        aos = t[start] if start == 0 else _crossing(t[start - 1], t[start], el_deg[start - 1], el_deg[start], min_el_deg)
        los = t[end] if end == n - 1 else _crossing(t[end], t[end + 1], el_deg[end], el_deg[end + 1], min_el_deg)
        seg = slice(start, end + 1)
        j = start + int(np.argmax(el_deg[seg]))
        # parabolic refinement of the elevation peak
        t_peak, el_peak = t[j], el_deg[j]
        if 0 < j < n - 1:
            y0, y1, y2 = el_deg[j - 1], el_deg[j], el_deg[j + 1]
            denom = y0 - 2 * y1 + y2
            if denom < 0:
                off = 0.5 * (y0 - y2) / denom
                t_peak = t[j] + off * (t[j + 1] - t[j])
                el_peak = y1 - 0.25 * (y0 - y2) * off
        passes.append(Pass(aos, los, float(el_peak), float(t_peak),
                           float(az_deg[start]), float(az_deg[end])))
    return passes


def slant_range_m(elevation_deg, altitude_m) -> np.ndarray:
    """Distance station -> satellite for a spherical Earth at a given elevation angle."""
    el = np.radians(np.asarray(elevation_deg, dtype=float))
    r = R_E + altitude_m
    return np.sqrt(r ** 2 - (R_E * np.cos(el)) ** 2) - R_E * np.sin(el)
