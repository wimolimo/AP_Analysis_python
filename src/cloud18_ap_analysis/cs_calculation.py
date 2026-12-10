"""Vapor condensation sinks from CLOUD18 SMPS number size distributions."""

import numpy as np
from scipy.constants import R, torr

from .interpolation import resample
from .models import Channel

CS_SA_CHANNEL = "CS_H2SO4"
CS_RO2_CHANNEL = "CS_C10H15O4"
MASS_SA_G_MOL = 98.08
MASS_RO2_G_MOL = 199.23


def _bin_widths(diameters_nm):
    # The merged CLOUD18 SMPS header supplies centers in nm and dN/dlog10(Dp).
    # Infer edges halfway between centers in log space and extend the outer
    # edges by half the nearest center spacing.
    if (len(diameters_nm) < 2 or not np.all(np.isfinite(diameters_nm))
            or np.any(diameters_nm <= 0) or np.any(np.diff(diameters_nm) <= 0)):
        raise ValueError("CS requires at least two increasing positive SMPS bin centers")
    centers = np.log10(diameters_nm)
    edges = np.r_[centers[0] - (centers[1] - centers[0]) / 2,
                  (centers[:-1] + centers[1:]) / 2,
                  centers[-1] + (centers[-1] - centers[-2]) / 2]
    return np.diff(edges)


def _sa_diffusivity(temperature_k, pressure_pa):
    # Hanson & Eisele's 71 Torr cm²/s at 298 K in N2, used as an air proxy.
    # Tang et al. (2014), Sect. 3.2: https://doi.org/10.5194/acp-14-9233-2014
    # Fuller temperature scaling extrapolates the measurement to CLOUD18 T.
    # Tang et al. (2015), Eq. 10: https://doi.org/10.5194/acp-15-5585-2015
    pressure_torr = pressure_pa / torr
    return 71.0 * (temperature_k / 298.0)**1.75 / pressure_torr * 1e-4


def _ro2_diffusivity(temperature_k, pressure_pa):
    # Fuller estimate for C10H15O4 in air, using atomic diffusion volumes and
    # no ring correction. Tang et al. (2015), Eqs. 7–9 and Sect. 2.2:
    # https://doi.org/10.5194/acp-15-5585-2015
    vapor_volume = 10 * 15.9 + 15 * 2.31 + 4 * 6.11
    air_volume = 19.7
    air_mass_g_mol = 28.97
    fuller_mass = 2 / (1 / MASS_RO2_G_MOL + 1 / air_mass_g_mol)
    volume_sum = np.cbrt(vapor_volume) + np.cbrt(air_volume)
    pressure_torr = pressure_pa / torr
    return (1.0868 * temperature_k**1.75
            / (pressure_torr * np.sqrt(fuller_mass) * volume_sum**2) * 1e-4)


def _sink(diameters_m, number_m3, temperature_k, diffusivity_m2_s, mass_g_mol):
    # Vapor-based Knudsen number in the stationary, large-particle limit.
    # Tang et al. (2015), Eqs. 5–6: https://doi.org/10.5194/acp-15-5585-2015
    speed = np.sqrt(8 * R * temperature_k / (np.pi * mass_g_mol * 1e-3))
    mean_free_path = 3 * diffusivity_m2_s / speed
    kn = 2 * mean_free_path[:, None] / diameters_m
    # Fuchs–Sutugin with unit accommodation. This is the SA baseline and
    # a maximum-uptake scenario for RO2 if each accommodated molecule stays (alpha = 1).
    # https://www.nature.com/articles/s42004-019-0200-x (Eq. 3)
    beta = (1 + kn) / (1 + 0.377 * kn + (4 / 3) * kn * (1 + kn))
    # Discrete form of the condensation-sink integral in Supplement S1:
    # https://acp.copernicus.org/articles/20/1/2020/acp-20-1-2020-supplement.pdf
    return 2 * np.pi * diffusivity_m2_s * np.sum(
        diameters_m * beta * number_m3, axis=1
    )


def condensation_sink_traces(times_ms, diameters_nm, dndlogdp, temperature,
                            *, pressure_pa):
    """Return SA and RO2 sink channels in s^-1 at the original SMPS times."""
    diameters_nm = np.asarray(diameters_nm, dtype=float)
    if not np.isfinite(pressure_pa) or pressure_pa <= 0:
        raise ValueError("CS pressure must be positive and finite")
    diameters_m = diameters_nm * 1e-9
    number_m3 = np.asarray(dndlogdp, dtype=float) * _bin_widths(diameters_nm) * 1e6
    # Keep incomplete scans missing rather than treating missing bins as zero.
    number_m3 = np.where(np.isfinite(number_m3) & (number_m3 >= 0), number_m3, np.nan)
    # Project interpolation policy: no extrapolation or gaps over 30 minutes.
    temperature_k = resample(temperature, times_ms).values + 273.15
    temperature_k = np.where(temperature_k > 0, temperature_k, np.nan)
    return (
        Channel(CS_SA_CHANNEL, times_ms, _sink(
            diameters_m, number_m3, temperature_k,
            _sa_diffusivity(temperature_k, pressure_pa), MASS_SA_G_MOL)),
        Channel(CS_RO2_CHANNEL, times_ms, _sink(
            diameters_m, number_m3, temperature_k,
            _ro2_diffusivity(temperature_k, pressure_pa), MASS_RO2_G_MOL)),
    )
