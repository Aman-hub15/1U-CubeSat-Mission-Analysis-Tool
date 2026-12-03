"""
RF link budget (all quantities in dB units).

    EIRP      = P_tx[dBW] + G_tx - L_tx_line
    FSPL      = 20 log10(4 pi d f / c)
    C/N0      = EIRP - FSPL - L_atm - L_pol - L_point + G_rx - L_rx_line - 10 log10(k T_sys)
    Eb/N0     = C/N0 - 10 log10(R_b)
    margin    = Eb/N0 - (Eb/N0)_required - implementation loss
"""
from __future__ import annotations

import numpy as np

from .constants import C_LIGHT, K_BOLTZMANN_DB


def db(x):
    return 10.0 * np.log10(x)


def fspl_db(distance_m, freq_hz):
    return 20.0 * np.log10(4.0 * np.pi * np.asarray(distance_m) * freq_hz / C_LIGHT)


def link_budget(link: dict, distance_m) -> dict:
    """Evaluate a link budget at one or more slant ranges. Returns a dict of dB terms."""
    p_tx_dbw = db(link["tx_power_w"])
    eirp = p_tx_dbw + link["tx_antenna_gain_dbi"] - link["tx_line_loss_db"]
    fspl = fspl_db(distance_m, link["frequency_hz"])
    other = link["atmospheric_loss_db"] + link["polarization_loss_db"] + link["pointing_loss_db"]
    rx_gain = link["rx_antenna_gain_dbi"] - link["rx_line_loss_db"]
    noise_density = K_BOLTZMANN_DB + db(link["system_noise_temp_k"])
    c_n0 = eirp - fspl - other + rx_gain - noise_density
    eb_n0 = c_n0 - db(link["data_rate_bps"])
    margin = eb_n0 - link["required_ebn0_db"] - link["implementation_loss_db"]
    return {"P_tx [dBW]": p_tx_dbw, "EIRP [dBW]": eirp, "Free-space path loss [dB]": fspl,
            "Atm + pol + pointing losses [dB]": other, "Rx gain - line loss [dB]": rx_gain,
            "Noise density kT [dBW/Hz]": noise_density, "C/N0 [dB-Hz]": c_n0,
            "Data rate [dB-bit/s]": db(link["data_rate_bps"]), "Eb/N0 [dB]": eb_n0,
            "Required Eb/N0 + impl. loss [dB]": link["required_ebn0_db"] + link["implementation_loss_db"],
            "Margin [dB]": margin}
