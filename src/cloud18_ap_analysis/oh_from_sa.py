"""Steady-state OH inferred from sulfuric acid loss."""

import numpy as np

from .interpolation import resample
from .models import Channel
from .units import AVOGADRO_CONSTANT, GAS_CONSTANT

OH_FROM_SA_CU_CIMS_CHANNEL = "OH_from_SA_CU_CIMS"
OH_FROM_SA_MFCS_CHANNEL = "OH_from_SA_MFCs"
SO2_CHANNEL = "SO2_pptv_CU_CIMS"
DILUTION_RATE_S = 2e-4


def oh_from_sa_trace(sa, wall, so2, temperature, *, pressure_pa,
                     channel_name=OH_FROM_SA_CU_CIMS_CHANNEL):
    """Return inferred OH in pptv on the shared SA and wall-loss time axis."""
    if not np.array_equal(sa.time, wall.time):
        raise ValueError("SA and wall loss must share the same timestamps")
    temp_k = resample(temperature, sa.time).values + 273.15
    so2_pptv = resample(so2, sa.time).values
    valid = (np.isfinite(sa.values) & (sa.values >= 0)
             & np.isfinite(wall.values) & (wall.values >= 0)
             & np.isfinite(so2_pptv) & (so2_pptv > 0)
             & np.isfinite(temp_k) & (temp_k > 0))
    t = temp_k[valid]
    air = pressure_pa * AVOGADRO_CONSTANT / (GAS_CONSTANT * t) * 1e-6
    # Sun et al. (2022), Table 2 Method 1, Eqs. (3)–(4), dry N2 approximation.
    k_inf = 2e-12
    reduced_pressure = 3.03e-31 * (t / 300)**-4.10 * air / k_inf
    log_fc = np.log10(0.58)
    width = 0.75 - 1.27 * log_fc
    broadening = 10**(log_fc / (1 + (np.log10(reduced_pressure) / width)**2))
    k_oh_so2 = k_inf * reduced_pressure / (1 + reduced_pressure) * broadening
    so2_density = so2_pptv[valid] * 1e-12 * air
    sa_loss = (wall.values[valid] + DILUTION_RATE_S) * sa.values[valid]
    oh = np.full(sa.time.shape, np.nan)
    oh[valid] = sa_loss / (k_oh_so2 * so2_density) / air * 1e12
    return Channel(channel_name, sa.time, oh)
