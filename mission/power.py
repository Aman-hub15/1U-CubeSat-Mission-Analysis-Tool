"""
Power analysis: solar generation of body-mounted panels, load profile and battery state of charge.

Generation from face i:  P_i = S * eta * A_cells,i * packing * (1 - degradation) * max(0, n_i . s)
in sunlight, zero in eclipse.

Attitude modes:
  "nadir"    : body +Z points to nadir, +X along the velocity (LVLH frame)
  "tumbling" : random attitude; a convex body's mean projected area is (total area)/4
"""
from __future__ import annotations

import numpy as np

from .constants import SOLAR_CONSTANT

FACE_NORMALS = {"+X": [1, 0, 0], "-X": [-1, 0, 0], "+Y": [0, 1, 0],
                "-Y": [0, -1, 0], "+Z": [0, 0, 1], "-Z": [0, 0, -1]}


def lvlh_axes(r_eci: np.ndarray, v_eci: np.ndarray):
    """Body axes of a nadir-pointing spacecraft: x = along-track, z = nadir, y completes."""
    z = -r_eci / np.linalg.norm(r_eci, axis=1)[:, None]
    h = np.cross(r_eci, v_eci)
    y = -h / np.linalg.norm(h, axis=1)[:, None]
    x = np.cross(y, z)
    return x, y, z


def generation_w(cfg_power: dict, r_eci, v_eci, s_hat, shadow, jd=None) -> np.ndarray:
    """Solar-array power [W] at each time step."""
    cells = cfg_power["cell_area_per_face_m2"]           # dict face -> active cell area [m^2]
    eta = cfg_power["cell_efficiency"]
    k = cfg_power["packing_factor"] * (1.0 - cfg_power["degradation"]) * cfg_power["mppt_efficiency"]
    flux = SOLAR_CONSTANT * (sun_distance_factor(jd) if jd is not None else np.ones(len(r_eci)))
    mode = cfg_power["attitude"]

    if mode == "tumbling":
        total = sum(cells.values())
        p = flux * eta * k * total / 4.0
    elif mode == "nadir":
        x, y, z = lvlh_axes(r_eci, v_eci)
        axes = {"X": x, "Y": y, "Z": z}
        p = np.zeros(len(r_eci))
        for face, area in cells.items():
            n_body = np.array(FACE_NORMALS[face], float)
            sign = n_body[np.nonzero(n_body)[0][0]]
            n_eci = sign * axes[face[1]]
            cos_inc = np.clip(np.sum(n_eci * s_hat, axis=1), 0.0, None)
            p += flux * eta * k * area * cos_inc
    else:
        raise ValueError("power.attitude must be 'nadir' or 'tumbling'")
    return np.where(shadow, 0.0, p)


def load_w(cfg_power: dict, in_contact: np.ndarray) -> np.ndarray:
    """Load profile [W]: continuous loads (x duty cycle) plus transmitter during contacts."""
    base = sum(item["power_w"] * item["duty_cycle"] for item in cfg_power["loads"])
    tx = cfg_power["transmitter_power_w"]
    return base + tx * in_contact.astype(float)


def battery_soc(gen_w, load_w_arr, dt_s, capacity_wh, initial_soc, charge_eff, discharge_eff):
    """Battery state of charge (0..1) with charge/discharge efficiencies and a full-battery clamp."""
    soc = np.empty(len(gen_w))
    e = initial_soc * capacity_wh
    cap = capacity_wh
    for i, (g, l) in enumerate(zip(gen_w, load_w_arr)):
        net = g - l
        de = net * charge_eff if net > 0 else net / discharge_eff
        e = min(cap, max(0.0, e + de * dt_s / 3600.0))
        soc[i] = e / cap
    return soc


def orbit_average(values, t, period_s):
    """Average of a time series over each complete orbit. Returns (orbit index array, averages)."""
    n_orbits = int(t[-1] // period_s)
    idx = (t // period_s).astype(int)
    avgs = np.array([values[idx == k].mean() for k in range(n_orbits)])
    return np.arange(n_orbits), avgs


def sun_distance_factor(jd) -> np.ndarray:
    """(1 AU / r)^2 factor for the seasonal change of solar flux (±3.4 %)."""
    n = np.asarray(jd) - 2451545.0
    g = np.radians(np.mod(357.528 + 0.9856003 * n, 360.0))
    r_au = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g)
    return 1.0 / r_au ** 2
