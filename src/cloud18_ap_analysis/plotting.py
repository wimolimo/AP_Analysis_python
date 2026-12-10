from __future__ import annotations

import os
import sys
from pathlib import Path
from datetime import datetime, timedelta
import calendar
from contextlib import contextmanager
from contextvars import ContextVar
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.transforms import Bbox
from matplotlib.colors import ListedColormap, LogNorm#
import matplotlib.patches as mpatches
import matplotlib.patheffects as path_effects
import itertools

from .models import Channel, Dataset, SMPSData
from . import config as cfg
from .loading import load_data
from .stages import get_stages
from .config import DPI, PAPER_LINE_COLORS, PAPER_UNSTACKED_SIZE, STAGE_SETTINGS

import pandas as pd
import warnings

plt.rcParams["agg.path.chunksize"] = cfg.PAPER_RC_PARAMS["agg.path.chunksize"]

_WINDOW_KIND = ContextVar("cloud18_plot_window_kind", default="overview")


@contextmanager
def _plot_window_kind(kind):
    token = _WINDOW_KIND.set(kind)
    try:
        yield
    finally:
        _WINDOW_KIND.reset(token)


def _maximize_window(fig):
    """Maximize supported GUI windows, keeping title bars and controls visible."""
    window = getattr(getattr(fig.canvas, "manager", None), "window", None)
    if window is None:
        return
    try:
        if hasattr(window, "showMaximized"):  # Qt
            window.showMaximized()
        elif hasattr(window, "state"):  # Tk on Windows
            window.state("zoomed")
        elif hasattr(window, "Maximize"):  # wx
            window.Maximize(True)
        # Process the resize before layout/savefig reads the canvas dimensions.
        flush = getattr(fig.canvas, "flush_events", None)
        if flush is not None:
            flush()
    except Exception:
        # Unsupported window managers must not prevent a plot from opening.
        pass


def set_plot_backend(backend: str):
    """Select a Matplotlib backend before plotting.

    ``interactive`` plotting normally works with the GUI backend selected by
    Matplotlib. Call this only if you need to force a particular backend.
    """
    backend = backend.lower()
    if backend in {"interactive", "gui"}:
        plt.ion()
    elif backend in {"noninteractive", "static"}:
        plt.ioff()
    else:
        plt.switch_backend(backend)


def _channel_datetimes(ch):
    return [
        datetime.utcfromtimestamp(t / 1000.0)
        if np.isfinite(t)
        else datetime(1970, 1, 1)
        for t in ch.time
    ]


def _datetime_to_unix_ms(dt):
    return (calendar.timegm(dt.timetuple()) + dt.microsecond / 1_000_000.0) * 1000.0


def _present(fig, interactive=False, savepath=None):
    if interactive:
        plt.show(block=True)
    else:
        filepath = Path(savepath or "display.png")
        filepath.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(filepath, dpi=DPI, bbox_inches="tight")
        print(f"Figure saved to {filepath}")
        try:
            if sys.platform.startswith("win"):
                os.startfile(str(filepath))
            elif sys.platform == "darwin":
                os.system(f'open "{filepath}"')
            else:
                os.system(f'xdg-open "{filepath}" >/dev/null 2>&1 &')
        except Exception:
            pass
    return None


def _get_next_colors(n):
    """Gets the next `n` colors from the global color generator."""
    if n <= 0:
        return []
    # Take the next n colors from the generator
    return [next(_COLOR_GENERATOR) for _ in range(n)]

def _reset_color_cycle():
    """Resets the global color generator to the beginning of the list."""
    global _COLOR_GENERATOR
    _COLOR_GENERATOR = itertools.cycle(PAPER_LINE_COLORS)


def _append_to_filename(path, tag):
    if not tag:
        return path
    p = Path(path)
    return str(p.with_name(f"{p.stem}_{tag}{p.suffix}"))


def _smoothing_label(window):
    if window is None:
        return ""
    seconds = _window_seconds(window)
    ms = round(seconds * 1000)
    if ms >= 3600000 and ms % 3600000 == 0:
        return f"avg{ms // 3600000}h"
    if ms >= 60000 and ms % 60000 == 0:
        return f"avg{ms // 60000}min"
    if ms >= 1000 and ms % 1000 == 0:
        return f"avg{ms // 1000}s"
    return f"avg{ms}ms"


def _window_seconds(window):
    if isinstance(window, timedelta):
        return window.total_seconds()
    if isinstance(window, (int, float)):
        # Numeric smoothing values are interpreted as seconds.
        return float(window)
    raise TypeError("smoothing must be a datetime.timedelta, seconds, or None")


def _smooth_channel(ch, window):
    half_w = _window_seconds(window) * 1000.0 / 2.0
    out = np.full(len(ch.time), np.nan)

    valid = np.isfinite(ch.values) & np.isfinite(ch.time)
    vi = np.flatnonzero(valid)
    if len(vi) == 0:
        return Channel(ch.name, ch.time.copy(), out)

    all_idx = np.flatnonzero(np.isfinite(ch.time))
    all_idx = all_idx[np.argsort(ch.time[all_idx])]
    valid_idx = vi[np.argsort(ch.time[vi])]
    times_valid = ch.time[valid_idx]

    left = 0
    right = -1
    running_sum = 0.0
    running_count = 0

    for i in all_idx:
        t = ch.time[i]
        hi = t + half_w
        lo = t - half_w

        while right + 1 < len(valid_idx) and times_valid[right + 1] <= hi:
            right += 1
            running_sum += ch.values[valid_idx[right]]
            running_count += 1

        while left <= right and times_valid[left] < lo:
            running_sum -= ch.values[valid_idx[left]]
            running_count -= 1
            left += 1

        if running_count:
            out[i] = running_sum / running_count

    return Channel(ch.name, ch.time.copy(), out)


def _maybe_smooth(channels, smoothing):
    if smoothing is None:
        return channels
    return [_smooth_channel(ch, smoothing) for ch in channels]


def _resolve_channels(data, requested):
    if requested is None or requested == []:
        return [data.channels[k] for k in sorted(data.channels)]
    return [x if isinstance(x, Channel) else data.channels[str(x)] for x in requested]


def _padded_ylims(ymin, ymax):
    if not np.isfinite(ymin) or not np.isfinite(ymax):
        return None
    if ymin == ymax:
        if ymin == 0:
            return (-1, 1)
        margin = abs(ymin) * 0.05
    else:
        margin = (ymax - ymin) * 0.05
    return ymin - margin, ymax + margin


def _compute_ylims(channels, xlims=None, yscale="linear"):
    xlims = xlims
    ys = []
    for ch in channels:
        mask = np.isfinite(ch.values)
        if yscale == "log":
            mask &= ch.values > 0
        if xlims is not None:
            lo = _datetime_to_unix_ms(xlims[0])
            hi = _datetime_to_unix_ms(xlims[1])
            mask &= (ch.time >= lo) & (ch.time <= hi)
        ys.extend(ch.values[mask])
    if not ys:
        return None
    if yscale == "log":
        lo, hi = float(np.log10(np.min(ys))), float(np.log10(np.max(ys)))
        margin = (hi - lo) * 0.05 if hi > lo else 0.05
        return 10.0 ** (lo - margin), 10.0 ** (hi + margin)
    return _padded_ylims(float(np.min(ys)), float(np.max(ys)))


def _apply_ylims(ax, yl, channels, xlims):
    if yl is not None:
        ax.set_ylim(*yl)
    else:
        computed = _compute_ylims(channels, xlims, yscale=ax.get_yscale())
        if computed:
            ax.set_ylim(*computed)


def _get_stage_label(stage, key):
    if key is None or key == "stage":
        return stage["stage"]
    if key == "type":
        return f'{stage["stage"]}: {stage["type"]}'
    if key == "onlytype":
        return stage["type"]
    if key == "description":
        return stage["description"] or stage["stage"]
    if key == "comments":
        return stage["comments"] or stage["stage"]
    if key == "details":
        d = "\n".join(stage["details"])
        return d or stage["stage"]
    if key == "full":
        return " - ".join(x for x in [stage["stage"], stage["type"], stage["description"]] if x)
    return stage["stage"]


def _print_stage_details(stage):
    lines = [
        f"Stage {stage['stage']}",
        f"Time: {stage['time'].isoformat(sep=' ') if stage['time'] else 'n/a'}",
        f"Type: {stage['type'] or 'n/a'}",
        f"Description: {stage['description'] or 'n/a'}",
        f"Comments: {stage['comments'] or 'n/a'}",
    ]
    if stage["details"]:
        lines.append("Details:")
        lines.extend(f"  {detail}" for detail in stage["details"])
    print("\n" + "\n".join(lines))


def _interval_label(index):
    return rf"$t_{{{int(index)}}}$"


def _shade_intervals(ax, ranges, label_intervals=False, xlims=None, shade=True):
    """Shared t_i styling; preserve numbering when cropping the time window."""
    for index, (start, stop) in enumerate(ranges or [], 1):
        if not isinstance(start, datetime) or not isinstance(stop, datetime):
            raise TypeError("Intervals must contain datetime pairs")
        if start.tzinfo is not None or stop.tzinfo is not None or stop < start:
            raise ValueError("Intervals must be ordered timezone-naive UTC pairs")
        left, right = start, stop
        if xlims is not None:
            left, right = max(start, xlims[0]), min(stop, xlims[1])
            if right < left:
                continue
        if shade:
            patch = ax.axvspan(left, right, color=cfg.IMPORTANT_RANGE_COLOR,
                              alpha=cfg.IMPORTANT_RANGE_ALPHA, linewidth=0, zorder=0)
            patch.set_gid("averaging-interval")
        if label_intervals:
            ax.text(left + (right-left)/2, 0.85, _interval_label(index),
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=cfg.PAPER_LABEL_SIZE,
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1),
                    clip_on=True, zorder=5)


def _draw_time_context(ax, ranges=None, label_intervals=False, xlims=None,
                       fan_speed_data=None, heatmap=False):
    _shade_intervals(ax, ranges, label_intervals, xlims=xlims, shade=not heatmap)
    if fan_speed_data is not None and not heatmap:
        strip = bool(ranges)
        patches = _draw_fan_speed_shading(
            ax, fan_speed_data, ymax=0.035 if strip else 1.0,
            alpha=0.65 if strip else 0.2, zorder=4 if strip else 0,
        ) or []
        for patch in patches:
            patch.set_gid("fan-strip" if strip else "fan-shading")


def _add_fan_legend(ax, loc="upper right"):
    patches = [p for p in ax.patches if p.get_gid() in {"fan-strip", "fan-shading"}]
    if patches:
        handles, labels = ax.get_legend_handles_labels()
        ax.legend([mpatches.Patch(color="gray", alpha=patches[0].get_alpha())] + handles,
                  ["Fan speed 12%"] + labels, loc=loc)


def _draw_stages(ax, stages, xlims=None, print_details=False, label_y=None):
    """
    Draw stage markers and labels.

    - Stage x-position follows the stage time.
    - Label y-position is fixed relative to the axes, so vertical zooming
      does not move the labels.
    - Lines and labels are clipped to the axes during zooming/panning.
    - Stages without a valid timestamp are skipped.
    """
    if label_y is None:
        label_y = 0.05 if any(p.get_gid() == "fan-strip" for p in ax.patches) else 0.02
    stage_data = get_stages()

    if not stage_data:
        print("Warning: no stages loaded.")
        return

    for stage in stage_data:

        # Keep the timestamp extraction used by the original stage structure.
        stage_time = stage.get("time")

        # Some stage entries may not contain a valid timestamp.
        if stage_time is None:
            continue

        # Don't create artists for stages outside the initially requested
        # plotting range.
        if xlims is not None:
            if stage_time < xlims[0] or stage_time > xlims[1]:
                continue

        label = _get_stage_label(stage, stages)

        # Vertical stage marker.
        ax.axvline(
            stage_time,
            linewidth=0.8,
            alpha=0.7,
            clip_on=True,
        )

        # Mixed coordinate system:
        # x -> data coordinates (stage time)
        # y -> axes coordinates (0 = bottom, 1 = top)
        #
        # Therefore the label stays at the same vertical position even
        # when the y-axis is zoomed or rescaled.
        ax.annotate(
            label,
            xy=(stage_time, label_y),
            xycoords=("data", "axes fraction"),
            xytext=(3, 0),
            textcoords="offset points",
            rotation=90,
            va="bottom",
            ha="left",
            fontsize=7,
            annotation_clip=True,
            clip_on=True,
        )

        if print_details:
            details = stage.get("details", [])
            print(f"\n--- {label} ---")
            for detail in details:
                print(f"  {detail}")


def _draw_fan_speed_shading(ax, data, fan_speed_col="Fan_BOT_Speed", threshold=50,
                            ymin=0.0, ymax=1.0, alpha=0.2, zorder=0):
    """
    Draws shaded gray regions on an axis where fan speed is below a threshold.
    ymin/ymax are axis-relative heights; defaults preserve full-height shading.
    This version uses pure NumPy to find the contiguous blocks.

    Args:
        ax: The matplotlib Axes object to draw on.
        data: The Dataset object containing the channels.
        fan_speed_col: The name of the fan speed Channel in the Dataset.
        threshold: The fan speed percentage to use as a threshold.
    """
    # 1. Safely get the fan speed Channel
    if fan_speed_col not in data.channels:
        warnings.warn(f"Fan speed channel '{fan_speed_col}' not found. Cannot draw shading.")
        return

    fan_channel = data.channels[fan_speed_col]
    if fan_channel.time.size < 2:  # Need at least 2 points to find blocks
        return

    # 2. Convert time array to datetimes for plotting with axvspan
    # This is the only part where Pandas is useful here.
    time_as_datetime = pd.to_datetime(fan_channel.time, unit='ms')
    n_times = len(time_as_datetime)
    
    # 3. Find contiguous blocks using pure NumPy
    is_low = fan_channel.values < threshold

    # Find the indices where the state changes
    # Pad with False at both ends to catch changes at the very start/end
    padded_is_low = np.concatenate(([False], is_low, [False]))
    # Use diff() to find changes: +1 means start of a low block, -1 means end
    diffs = np.diff(padded_is_low.astype(np.int8))
    
    start_indices = np.where(diffs == 1)[0]
    end_indices = np.where(diffs == -1)[0]

    patches = []
    # 4. Draw a shaded region for each start/end pair
    for start_idx, end_idx in zip(start_indices, end_indices):
        # Get the corresponding start and end times
        start_time = time_as_datetime[start_idx]
        # The end_idx from diff corresponds to the start of the "low" period,
        # so it's the correct exclusive end time for our high period span.
        if end_idx < n_times:
            end_time = time_as_datetime[end_idx]
        else:
            end_time = time_as_datetime[-1]

        patches.append(ax.axvspan(
            start_time,
            end_time,
            color='gray',
            ymin=ymin, ymax=ymax,
            alpha=alpha,
            zorder=zorder,
            linewidth=0
        ))
    return patches


def _style_axis(ax, yscale="linear"):
    ax.grid(True, alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(True)
    ax.spines["right"].set_color("black")
    ax.spines["right"].set_linewidth(ax.spines["left"].get_linewidth())
    ax.tick_params(width=0.75, length=3)
    ax.set_yscale(yscale)


def _plot_on_axis(ax, channels, colors, offset=0):
    entries = []
    for j, ch in enumerate(channels):
        line, = ax.plot(_channel_datetimes(ch), ch.values,
                        label=ch.name, color=colors[offset + j])
        entries.append((line, ch.name))
    return entries


def _parse_panel_ylims(yl, is_dual):
    if yl is None:
        return None, None
    if not is_dual:
        if isinstance(yl, tuple) and len(yl) == 2 and not all(isinstance(x, (int, float)) for x in yl):
            return yl[0], None
        return yl, None
    if isinstance(yl, tuple) and len(yl) == 2:
        if all(isinstance(x, (int, float)) for x in yl):
            return yl, None
        return yl[0], yl[1]
    return yl, None


def _prepare_savepath(savepath, smoothing):
    tag = _smoothing_label(smoothing)
    return (_append_to_filename(savepath, tag) if savepath and tag else savepath), tag


def _configure_figure(fig):
    fig.tight_layout()

def _is_smps_data(data):
    return isinstance(data, SMPSData) or all(
        hasattr(data, attr) for attr in ("time", "diameters", "dNdlogDp")
    )

def _smps_time_to_mpl(time_values):
    """Convert SMPS datetime/object time array to Matplotlib date numbers."""
    out = []
    valid = []

    for t in time_values:
        if isinstance(t, datetime):
            out.append(mdates.date2num(t))
            valid.append(True)
        elif isinstance(t, np.datetime64):
            if np.isnat(t):
                out.append(np.nan)
                valid.append(False)
            else:
                py_dt = t.astype("datetime64[ms]").astype(datetime)
                out.append(mdates.date2num(py_dt))
                valid.append(True)
        else:
            out.append(np.nan)
            valid.append(False)

    return np.asarray(out, dtype=float), np.asarray(valid, dtype=bool)

def _prepare_smps_for_plot(smps):
    """Prepare SMPS data for pcolormesh.

    SMPSData.dNdlogDp is expected as time × diameter bins.
    Matplotlib wants C as diameter × time, so this transposes it.
    """
    time_num, valid_time = _smps_time_to_mpl(smps.time)

    diameters = np.asarray(smps.diameters, dtype=float)
    conc = np.asarray(smps.dNdlogDp, dtype=float)

    if conc.ndim != 2:
        raise ValueError("SMPS dNdlogDp must be a 2D array")

    n_time = len(time_num)
    n_diam = len(diameters)

    if conc.shape == (n_time, n_diam):
        conc = conc.T
    elif conc.shape == (n_diam, n_time):
        pass
    else:
        raise ValueError(
            "SMPS dNdlogDp shape does not match time/diameters. "
            f"Got {conc.shape}, expected {(n_time, n_diam)} or {(n_diam, n_time)}."
        )

    valid_diam = np.isfinite(diameters) & (diameters > 0)

    time_num = time_num[valid_time]
    diameters = diameters[valid_diam]
    conc = conc[np.ix_(valid_diam, valid_time)]

    conc_masked = np.ma.masked_where(
        (~np.isfinite(conc)) | (conc < 0),
        conc,
    )

    positive = conc[np.isfinite(conc) & (conc > 0)]

    if positive.size:
        q01, q99 = np.nanquantile(positive, [0.01, 0.99])
        vmin = max(1.0, float(q01))
        vmax = float(q99)
        if not np.isfinite(vmax) or vmax <= vmin:
            vmax = vmin * 10.0
    else:
        vmin, vmax = 1.0, 1e4

    norm = LogNorm(vmin=vmin, vmax=vmax, clip=True)

    return time_num, diameters, conc_masked, norm

def _plot_smps_on_axis(fig, ax, smps, ylabel=None, cbar_label=None,
                       xlims=None, ylims=None, cax=None):
    time_num, diameters, conc, norm = _prepare_smps_for_plot(smps)

    ax.set_ylabel(ylabel or "Diameter [nm]")
    ax.set_yscale("log")

    original_cmap = plt.get_cmap("inferno")
    new_colors = original_cmap(np.linspace(0, 1, 256))

    # Set the first color in the list (for the bottom of the scale) to black
    new_colors[0] = (0, 0, 0, 1) # RGBA for black
    cmap = ListedColormap(new_colors)
    cmap.set_bad("white")

    if len(time_num) == 0 or len(diameters) == 0 or conc.size == 0:
        ax.text(
            0.5, 0.5, "No SMPS data",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )
        return None
    mesh = ax.pcolormesh(
        time_num,
        diameters,
        conc,
        shading="auto",
        cmap=cmap,
        norm=norm,
    )

    # Keep every shared time axis in the same GridSpec column. Position only
    # the colorbar outside the SMPS panel; never shrink that panel separately.
    if cax is None:
        cax = fig.add_axes(ax.get_position().bounds)
        cax.set_subplotspec(ax.get_subplotspec())

        def colorbar_position(colorbar_ax, renderer):
            panel = ax.get_position()
            figure_width = fig.get_size_inches()[0]
            return Bbox.from_bounds(panel.x1 + 0.06 / figure_width, panel.y0,
                                    0.18 / figure_width, panel.height)

        cax.set_axes_locator(colorbar_position)
    cbar = fig.colorbar(mesh, cax=cax)
    cbar.set_label(cbar_label or "dN/dlogDp [cm⁻³]")

    ax.xaxis_date()

    if xlims:
        ax.set_xlim(*xlims)

    if ylims is not None:
        ax.set_ylim(*ylims)

    return mesh

def _plot_channels(channels, title="Overview", savepath=None, stacked=False,
                   interactive=False, xlims=None, ylims=None, smoothing=None,
                   stages=None, fan_speed_data=None, ylabel=None, yscale="log",
                   important_time_ranges=None, label_intervals=False):
    """Plot selected channels from one Dataset."""
    channels = _maybe_smooth(channels, smoothing)
    savepath, tag = _prepare_savepath(savepath, smoothing)
    if tag:
        title = f"{title} ({tag})"

    colors = _get_next_colors(len(channels))

    if stacked:
        fig, axes = plt.subplots(
            len(channels), 1,
            figsize=(PAPER_UNSTACKED_SIZE[0], 2 * max(1, len(channels))),
            sharex=True,
            squeeze=False,
        )
        axes = axes[:, 0]

        for i, (ax, ch) in enumerate(zip(axes, channels)):
            ax.plot(_channel_datetimes(ch), ch.values, color=colors[i])

            _draw_time_context(ax, important_time_ranges, label_intervals and i == 0, xlims,
                               fan_speed_data)

            ax.set_ylabel(f"{ch.name}\n{ylabel}" if ylabel else ch.name)
            ax.set_title(title if i == 0 else "")
            _style_axis(ax, yscale=yscale)
            ax.grid(True, which="both", axis="y", alpha=0.35)

            if i == len(channels) - 1:
                ax.set_xlabel("Time (UTC)")

            if xlims:
                ax.set_xlim(*xlims)

            yl = (
                ylims[i]
                if isinstance(ylims, (list, tuple))
                and not (
                    len(ylims) == 2
                    and all(isinstance(x, (int, float)) for x in ylims)
                )
                else ylims
            )
            _apply_ylims(ax, yl, [ch], xlims)

            if stages is not None:
                _draw_stages(
                    ax,
                    stages,
                    xlims,
                    print_details=(i == len(channels) - 1),
                )

        # A shared custom ylabel only makes sense for a single stacked channel.
        if ylabel is not None and len(axes) == 1:
            axes[0].set_ylabel(ylabel)

    else:
        fig, ax = plt.subplots(figsize=PAPER_UNSTACKED_SIZE)

        _draw_time_context(ax, important_time_ranges, label_intervals, xlims,
                           fan_speed_data)

        _plot_on_axis(ax, channels, colors)
        ax.set_title(title)
        ax.set_xlabel("Time (UTC)")

        if ylabel is not None:
            ax.set_ylabel(ylabel)

        _style_axis(ax, yscale=yscale)
        ax.grid(True, which="both", axis="y", alpha=0.35)
        ax.legend(loc="upper right")

        if xlims:
            ax.set_xlim(*xlims)

        _apply_ylims(ax, ylims, channels, xlims)

        if stages is not None:
            _draw_stages(ax, stages, xlims, print_details=True)

    _add_fan_legend(axes[0] if stacked else ax)

    _configure_save_and_present(fig, interactive, savepath)
    return None


def _configure_save_and_present(fig, interactive, savepath=None):
    maximize = (cfg.MAXIMIZE_TIME_TRACE_WINDOWS if _WINDOW_KIND.get() == "time_traces"
                else cfg.MAXIMIZE_OVERVIEW_WINDOWS)
    if maximize:
        # Use a large canvas in batch mode too. GUI resize events then replace
        # this fallback with the actual maximized canvas size when available.
        fig.set_size_inches(*cfg.MAXIMIZED_FIGURE_SIZE, forward=True)
        if interactive:
            _maximize_window(fig)
    # Preserve existing layout engines, especially constrained-layout colorbars.
    if fig.get_layout_engine() is None:
        fig.tight_layout()

    if savepath is not None:
        path = Path(savepath)
        path.parent.mkdir(parents=True, exist_ok=True)

        fig.savefig(path, dpi=DPI, bbox_inches="tight")
        print(f"Figure saved to {path}")

    if interactive:
        plt.show(block=True)
    else:
        plt.close(fig)


def plot_channel(ch, ylabel=None, title=None, savepath=None, interactive=False,
                 xlims=None, ylims=None, smoothing=None, yscale="linear"):
    """Plot one channel against UTC time with optional smoothing and limits."""
    ch = _maybe_smooth([ch], smoothing)[0]
    savepath, tag = _prepare_savepath(savepath, smoothing)
    title = title or ch.name
    ylabel = ylabel or ch.name
    if tag:
        title = f"{title} ({tag})"

    fig, ax = plt.subplots(figsize=PAPER_UNSTACKED_SIZE)
    ax.plot(_channel_datetimes(ch), ch.values)
    ax.set_title(title)
    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel(ylabel)
    _style_axis(ax, yscale=yscale)
    if xlims:
        ax.set_xlim(*xlims)
    _apply_ylims(ax, ylims, [ch], xlims)
    _configure_save_and_present(fig, interactive, savepath)


def plot_data(data_or_path, channels=None, stacked=False, savepath=None,
              interactive=False, xlims=None, ylims=None, ylabels=None,
              smoothing=None, stages=None, fan_speed_data=None, yscale="log",
                  important_time_ranges=None, label_intervals=False, outer_left_yaxis=None,
                  smps_overlay=None):
    """Plot on UTC axes. important_time_ranges optionally shades datetime pairs.

    label_intervals=True adds t_i tags in input order. None/[] disables intervals.
    Intervals are visual references only. Fan shading becomes a bottom strip
    when intervals are supplied. SMPS receives tags only, preserving heatmap colors.
    """
    _reset_color_cycle()
    if isinstance(data_or_path, (list, tuple)):
        return plot_datasets(
            data_or_path, channels=channels, savepath=savepath,
            interactive=interactive, xlims=xlims, ylims=ylims,
            ylabels=ylabels, smoothing=smoothing, stages=stages,
            fan_speed_data=fan_speed_data, yscale=yscale,
            important_time_ranges=important_time_ranges, label_intervals=label_intervals,
            outer_left_yaxis=outer_left_yaxis,
            smps_overlay=smps_overlay,
        )
    data = load_data(data_or_path) if isinstance(data_or_path, (str, Path)) else data_or_path

    if _is_smps_data(data):
        return plot_datasets(
            [data],
            channels=[None],
            savepath=savepath,
            interactive=interactive,
            xlims=xlims,
            ylims=[ylims] if ylims is not None else None,
            ylabels=[ylabels] if ylabels is not None else None,
            smoothing=smoothing,
            stages=stages,
            fan_speed_data=fan_speed_data,
            yscale=yscale,
            important_time_ranges=important_time_ranges, label_intervals=label_intervals,
            smps_overlay=smps_overlay,
        )

    selected = _resolve_channels(data, channels)
    title = Path(data_or_path).name if isinstance(data_or_path, (str, Path)) else "Data"
    ylabel = ylabels
    if isinstance(ylabels, (list, tuple)) and len(ylabels) == 1:
        ylabel = ylabels[0]

    return _plot_channels(
        selected, title=title, stacked=stacked, savepath=savepath,
        interactive=interactive, xlims=xlims, ylims=ylims,
        smoothing=smoothing, stages=stages, fan_speed_data=fan_speed_data,
        ylabel=ylabel, yscale=yscale,
        important_time_ranges=important_time_ranges, label_intervals=label_intervals,
    )


def plot_channels(channels, title="Overview", savepath=None, stacked=False,
                  interactive=False, xlims=None, ylims=None, fan_speed_data=None):
    """Plot an explicit sequence of Channel objects."""
    return _plot_channels(
        channels, title=title, savepath=savepath, stacked=stacked,
        interactive=interactive, xlims=xlims, ylims=ylims, fan_speed_data=fan_speed_data
    )


def plot_all(filepath, stacked=False, savepath=None, interactive=False,
             xlims=None, ylims=None):
    """Load a file and plot all available channels."""
    return plot_data(filepath, stacked=stacked, savepath=savepath,
                     interactive=interactive, xlims=xlims, ylims=ylims)


def plot_datasets(datasets, channels=None, savepath=None, interactive=False,
                  xlims=None, ylims=None, ylabels=None, smoothing=None,
                  stages=None, fan_speed_data=None, yscale="log",
                  important_time_ranges=None, label_intervals=False, outer_left_yaxis=None,
                  smps_overlay=None):
    """Plot multiple Dataset and/or SMPSData objects in stacked panels.

    Normal Dataset panels become line plots. ``yscale`` can be one scale
    string for all panels or a list with one entry per dataset. An entry can
    be a (left, right) tuple. SMPS diameters always use log.
    ``outer_left_yaxis`` optionally adds an independent axis to the first
    line panel as (channels, label, scale).
    ``smps_overlay`` optionally adds line traces to SMPS panels as
    (channels, label) on an independent logarithmic rate axis.

    SMPSData panels become particle-size heatmaps using:
        SMPSData.time
        SMPSData.diameters
        SMPSData.dNdlogDp

    For SMPS labels, use either:

        ylabels[i] = "Diameter [nm]"

    or:

        ylabels[i] = ("Diameter [nm]", "dN/dlogDp [cm⁻³]")
    """
    xlims = xlims
    resolved = [load_data(d) if isinstance(d, (str, Path)) else d for d in datasets]

    n = len(resolved)
    panel_scales = [yscale] * n if isinstance(yscale, str) else list(yscale)
    if len(panel_scales) != n:
        raise ValueError("yscale must be a scale string or one scale per dataset")
    if n == 0:
        return None

    if channels is None:
        specs = [None] * n
    elif isinstance(channels, (list, tuple)) and len(channels) == n and all(
        c is None or isinstance(c, (list, tuple)) for c in channels
    ):
        specs = list(channels)
    else:
        specs = [channels] * n

    fig = plt.figure(figsize=(PAPER_UNSTACKED_SIZE[0], 2 * n), constrained_layout=True)
    if smps_overlay is not None and any(_is_smps_data(data) for data in resolved):
        # A separate layout column reserves space for the colorbar and its
        # labels while keeping all time panels aligned during window resizing.
        grid = fig.add_gridspec(n, 2, width_ratios=(1, 0.018), wspace=0.02)
    else:
        grid = fig.add_gridspec(n, 1)
    axes = [fig.add_subplot(grid[i, 0]) for i in range(n)]
    for ax in axes[1:]:
        ax.sharex(axes[0])
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)

    for i, (data, spec) in enumerate(zip(resolved, specs)):
        ax = axes[i]
        panel_scale = panel_scales[i]
        left_scale, right_scale = ((panel_scale, panel_scale) if isinstance(panel_scale, str)
                                   else panel_scale)
        _style_axis(ax, yscale=left_scale)

        if i == n - 1:
            ax.set_xlabel("Time (UTC)")

        _draw_time_context(ax, important_time_ranges, label_intervals and i == 0, xlims,
                           fan_speed_data, heatmap=_is_smps_data(data))

        panel_ylims = ylims[i] if isinstance(ylims, list) and i < len(ylims) else ylims

        ylabel = ""
        right_ylabel = ""

        if ylabels is not None and i < len(ylabels):
            if isinstance(ylabels[i], tuple):
                ylabel = ylabels[i][0] if len(ylabels[i]) >= 1 else ""
                right_ylabel = ylabels[i][1] if len(ylabels[i]) >= 2 else ""
            else:
                ylabel = ylabels[i]

        # ── SMPS heatmap panel ─────────────────────────────────────
        if _is_smps_data(data):
            cax = fig.add_subplot(grid[i, 1]) if grid.ncols == 2 else None
            _plot_smps_on_axis(
                fig,
                ax,
                data,
                ylabel=ylabel or "Diameter [nm]",
                cbar_label=right_ylabel or "dN/dlogDp [cm⁻³]",
                xlims=xlims,
                ylims=panel_ylims,
                cax=cax,
            )
            if cax is not None and not cax.has_data():
                cax.remove()

            if smps_overlay is not None:
                traces, label = smps_overlay
                rate_ax = ax.twinx()
                rate_ax.set_yscale("log", nonpositive="mask")
                for side in ("top", "bottom", "left"):
                    rate_ax.spines[side].set_visible(False)
                rate_ax.grid(False)
                rate_ax.set_ylabel(label)
                colors = list(itertools.islice(itertools.cycle(("#55ebff", "#d1a8ffa0")), len(traces)))
                entries = _plot_on_axis(rate_ax, traces, colors)
                for line, _ in entries:
                    line.set_path_effects([path_effects.withStroke(linewidth=2.5, foreground="#222222")])
                _apply_ylims(rate_ax, None, traces, xlims)
                rate_ax.legend(loc="upper left", facecolor="#222222", labelcolor="white", framealpha=1)

            if stages is not None:
                _draw_stages(ax, stages, xlims, print_details=(i == n - 1))

            continue

        # ── Normal Dataset line panel ──────────────────────────────
        if not isinstance(data, Dataset):
            raise NotImplementedError(
                f"Unsupported dataset type: {type(data).__name__}. "
                "Expected Dataset or SMPSData."
            )

        ax.set_ylabel(ylabel or "")

        dual = isinstance(spec, tuple) and len(spec) == 2
        ax2 = None

        if dual:
            left = _maybe_smooth(_resolve_channels(data, spec[0]), smoothing)
            right = _maybe_smooth(_resolve_channels(data, spec[1]), smoothing)

            if not right:
                colors = _get_next_colors(len(left))
                _plot_on_axis(ax, left, colors)
                if left:
                    ax.legend(loc="upper left")
            else:
                total = len(left) + len(right)
                colors = _get_next_colors(total)

                _plot_on_axis(ax, left, colors)

                ax2 = ax.twinx()
                _style_axis(ax2, yscale=right_scale)
                # Only the primary (left) axis supplies grid lines.
                ax2.grid(False, which="both", axis="both")
                ax2.spines["right"].set_visible(True)
                ax2.spines["right"].set_color("black")
                ax2.spines["right"].set_linewidth(ax.spines["left"].get_linewidth())
                ax2.set_ylabel(right_ylabel or "")

                _plot_on_axis(ax2, right, colors, len(left))

                if left:
                    ax.legend(loc="upper left")
                if right:
                    ax2.legend(loc="upper right")

            if xlims:
                ax.set_xlim(*xlims)
                if ax2 is not None:
                    ax2.set_xlim(*xlims)

            left_yl, right_yl = _parse_panel_ylims(panel_ylims, is_dual=True)

            _apply_ylims(ax, left_yl, left, xlims)

            if ax2 is not None:
                _apply_ylims(ax2, right_yl, right, xlims)

        else:
            selected = _maybe_smooth(_resolve_channels(data, spec), smoothing)

            colors = _get_next_colors(len(selected))
            _plot_on_axis(ax, selected, colors)

            if selected:
                ax.legend(loc="upper left")

            if xlims:
                ax.set_xlim(*xlims)

            _apply_ylims(ax, panel_ylims, selected, xlims)

        if i == 0 and outer_left_yaxis is not None:
            outer_channels, outer_label, outer_scale = outer_left_yaxis
            outer = ax.twinx()
            _style_axis(outer, yscale=outer_scale)
            outer.grid(False, which="both", axis="both")
            outer.spines["left"].set_position(("outward", 62))
            outer.spines["left"].set_visible(True)
            outer.spines["right"].set_visible(False)
            outer.yaxis.tick_left()
            outer.yaxis.set_label_position("left")
            outer.set_ylabel(outer_label)
            traces = _maybe_smooth(_resolve_channels(data, outer_channels), smoothing)
            _plot_on_axis(outer, traces, _get_next_colors(len(traces)))
            _apply_ylims(outer, None, traces, xlims)
            if traces:
                outer.legend(loc="lower left")

        if stages is not None:
            _draw_stages(ax, stages, xlims, print_details=(i == n - 1))

    for ax in axes:
        if any(p.get_gid() in {"fan-strip", "fan-shading"} for p in ax.patches):
            _add_fan_legend(ax, loc="upper left")
            break

    if _WINDOW_KIND.get() == "time_traces":
        # Twin axes draw as separate layers. Draw legends at figure level,
        # where they can sit above every axis while keeping their axes anchors.
        legend_zorder = max(ax.get_zorder() for ax in fig.axes) + 1
        for ax in fig.axes:
            legend = ax.get_legend()
            if legend is not None:
                legend.remove()
                legend.set_zorder(legend_zorder)
                legend.get_frame().set_alpha(1)
                fig.add_artist(legend)

    if smoothing is not None:
        tag = _smoothing_label(smoothing)
        if savepath:
            savepath = _append_to_filename(savepath, tag)
        axes[0].set_title(tag)

    _configure_save_and_present(fig, interactive, savepath)
    return None
