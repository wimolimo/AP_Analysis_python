"""Prepare chamber SO2 from the three SO2 mass flow controllers."""

import numpy as np

from .interpolation import resample
from .models import Channel, Dataset


SO2_FROM_MFCS_CHANNEL = "SO2_from_MFCs"
MFC_CHANNELS = ("MFC110", "MFC111", "MFC112")
BOTTLE_SO2_PPTV = 25_000_000
TOTAL_FLOW_MLPM = 380_000


def load_so2_mfcs(path, time_range=None):
    from .loading import _load_normal_format

    raw = _load_normal_format(path, time_range=time_range)
    channels = {}
    for name in MFC_CHANNELS:
        source = raw[f"Flows/CLD_Di_XMFC7{name.removeprefix('MFC')}/measured"]
        channels[name] = Channel(name, source.time, source.values)
    return Dataset(channels)


def _align_flow(flow, time):
    values = resample(flow, time).values
    # Keep recorded values (including missing values) at exact matches.
    _, target_indices, source_indices = np.intersect1d(time, flow.time, return_indices=True)
    values[target_indices] = flow.values[source_indices]
    return values


def so2_from_mfcs_trace(flows):
    """Evaluate on the MFC112 clock so interpolation cannot change BP state."""
    mfc110, mfc111, mfc112 = (flows[name] for name in MFC_CHANNELS)
    time = mfc112.time
    q1 = _align_flow(mfc110, time)
    q2 = _align_flow(mfc111, time)
    q3 = mfc112.values

    values = np.full(time.shape, np.nan)
    bp_open = np.isfinite(q1) & (q3 == 0)
    dilution_flow = q1 + q2
    bp_closed = (np.isfinite(q1) & np.isfinite(q2) & np.isfinite(q3)
                 & (q3 != 0) & (dilution_flow != 0))
    values[bp_open] = BOTTLE_SO2_PPTV * q1[bp_open] / TOTAL_FLOW_MLPM
    values[bp_closed] = (BOTTLE_SO2_PPTV * (q1[bp_closed] / dilution_flow[bp_closed])
                         * (q3[bp_closed] / TOTAL_FLOW_MLPM))
    return Channel(SO2_FROM_MFCS_CHANNEL, time, values)
