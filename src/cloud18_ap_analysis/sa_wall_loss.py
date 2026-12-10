"""Fan-dependent CLOUD sulfuric acid wall loss."""

import numpy as np

from .interpolation import resample
from .models import Channel

REFERENCE_TEMPERATURE_K = 278.0
REFERENCE_PRESSURE_PA = 97000.0
FAN_CHANNEL = "Fan_BOT_Speed"
TEMPERATURE_CHANNEL = "TE_Calib_3"
WALL_LOSS_CHANNEL = "SA_wall_loss_s_inv"
# Constant, linear, and quadratic terms, with fan speed in percentage points.
REFERENCE_COEFFICIENTS = (8.914e-4, 9.753e-5, -2.080e-7)
REFERENCE_COEFFICIENT_ERRORS = (0.253e-4, 0.310e-5, 0.412e-7)


def fan_speed_at(channel, times):
    """Linearly interpolate between logged fan readings without extrapolation."""
    return resample(channel, times, max_gap_s=None).values


def sa_wall_loss_rate(fan_percent, temperature_k, pressure_pa=REFERENCE_PRESSURE_PA):
    """Evaluate nominal wall-only loss in s^-1 at the measured fan speed."""
    fan_percent = np.asarray(fan_percent, dtype=float)
    temperature_k = np.asarray(temperature_k, dtype=float)
    pressure_pa = np.asarray(pressure_pa, dtype=float)
    fan_percent = np.where(np.isfinite(fan_percent), fan_percent, np.nan)
    constant, linear, quadratic = REFERENCE_COEFFICIENTS
    reference_rate = constant + linear * fan_percent + quadratic * fan_percent**2
    temperature_k = np.where((temperature_k > 0) & np.isfinite(temperature_k), temperature_k, np.nan)
    pressure_pa = np.where((pressure_pa > 0) & np.isfinite(pressure_pa), pressure_pa, np.nan)
    return reference_rate * (temperature_k / REFERENCE_TEMPERATURE_K)**0.875 * (
        REFERENCE_PRESSURE_PA / pressure_pa)**0.5


def sa_wall_loss_trace(times, fan, temperature, *, pressure_pa=REFERENCE_PRESSURE_PA):
    """Calculate wall loss on the requested timestamps using chamber temperature in °C."""
    temp_k = resample(temperature, times).values + 273.15
    wall = sa_wall_loss_rate(fan_speed_at(fan, times), temp_k, pressure_pa)
    return Channel(WALL_LOSS_CHANNEL, times, wall)
