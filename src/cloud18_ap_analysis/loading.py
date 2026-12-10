from __future__ import annotations

import re
from pathlib import Path
from typing import Optional, Tuple, Iterable, List
from datetime import datetime, timezone
import calendar
import numpy as np
import pandas as pd

from .models import Channel, Dataset, SMPSData


def _datetime_to_unix_ms(dt: datetime) -> float:
    return (calendar.timegm(dt.timetuple()) + dt.microsecond / 1_000_000.0) * 1000.0


def _range_mask(time_ms, time_range):
    if time_range is None:
        return np.ones(len(time_ms), dtype=bool)
    lo = _datetime_to_unix_ms(time_range[0])
    hi = _datetime_to_unix_ms(time_range[1])
    return (time_ms >= lo) & (time_ms <= hi)

def _unix_seconds_to_datetime(value):
    """Convert unix seconds to datetime.

    Missing/NaN values are returned as np.nan so downstream code can filter them.
    """
    try:
        value = float(value)
    except Exception:
        return np.nan

    if not np.isfinite(value):
        return np.nan

    return datetime.utcfromtimestamp(round(value))


def _filter_time_range_dt(timestamps, time_range):
    """Return boolean mask for optional datetime range."""
    if time_range is None:
        return np.ones(len(timestamps), dtype=bool)

    start, stop = time_range
    mask = []

    for t in timestamps:
        if isinstance(t, datetime):
            mask.append(start <= t <= stop)
        else:
            mask.append(False)

    return np.asarray(mask, dtype=bool)

def _numeric_time_to_ms(values: np.ndarray) -> np.ndarray:
    finite = np.isfinite(values)
    if not np.any(finite):
        return values

    out = values.astype(float, copy=True)
    magnitude = float(np.nanmedian(np.abs(out[finite])))

    # Infer epoch unit by magnitude.
    if magnitude >= 1e17:      # nanoseconds
        out[finite] = out[finite] / 1_000_000.0
    elif magnitude >= 1e14:    # microseconds
        out[finite] = out[finite] / 1_000.0
    elif magnitude >= 1e11:    # milliseconds
        pass
    elif magnitude >= 1e8:     # seconds
        out[finite] = out[finite] * 1000.0

    return out


def _timestamps_to_unix_ms(series: pd.Series, preferred_format: str | None = None) -> np.ndarray:
    numeric = pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)
    finite_ratio = float(np.isfinite(numeric).mean()) if len(numeric) else 0.0

    # Some exports carry epoch timestamps instead of formatted datetime strings.
    if finite_ratio > 0.95:
        return _numeric_time_to_ms(numeric)

    if preferred_format is not None:
        timestamps = pd.to_datetime(series, format=preferred_format, errors="coerce")
    else:
        timestamps = pd.to_datetime(series, errors="coerce")

    # Fallback in case the strict format misses a variant.
    if timestamps.isna().all():
        timestamps = pd.to_datetime(series, errors="coerce")

    # Normalize to millisecond precision first so conversion is unit-stable
    # across pandas datetime resolutions (s/us/ns).
    time_ms = timestamps.to_numpy(dtype="datetime64[ms]").astype("int64").astype(float)
    invalid = timestamps.isna().to_numpy()
    time_ms[invalid] = np.nan
    return time_ms


def _report_trace_overlaps(paths, times_ms):
    """Report intersecting file coverage within the loaded time window (UTC)."""
    times = [np.unique(np.asarray(t)[np.isfinite(t)]) for t in times_ms]
    overlaps = False
    for i, current in enumerate(times):
        if not current.size:
            continue
        for j in range(i):
            previous = times[j]
            if not previous.size:
                continue
            start, stop = max(current[0], previous[0]), min(current[-1], previous[-1])
            if start <= stop:
                overlaps = True
                exact = np.intersect1d(previous, current).size
                print(f"WARNING: trace file time coverage overlaps (loaded window):\n"
                      f"  {paths[j]}\n  {paths[i]}\n"
                      f"  {pd.to_datetime(start, unit='ms')} to {pd.to_datetime(stop, unit='ms')} UTC; "
                      f"{exact} identical timestamps.\n"
                      "  Later listed file wins at identical timestamps; other samples are retained.")
    if overlaps:
        all_times = np.concatenate(times)
        duplicates = all_times.size - np.unique(all_times).size
        print(f"Trace merge: {duplicates} duplicate cross-file timestamp entries removed "
              "(counted once per timestamp, not per compound).")
    elif len(paths) > 1:
        print("Trace merge: no overlapping file time coverage in the loaded window.")


def load_data(filepath: str | Path | list[str | Path], time_range=None, *, channels=None):
    """Load one of the data formats used by the CLOUD18 analysis."""
    from .prepared import PreparedSource
    if isinstance(filepath, PreparedSource):
        return filepath.load(channels=channels, time_range=time_range)
    if channels is not None:
        data = load_data(filepath, time_range)
        return Dataset({name: data[name] for name in channels})
    if isinstance(filepath, (list, tuple)):
        if not filepath:
            raise ValueError("File list must not be empty")
        datasets = [load_data(path, time_range) for path in filepath]
        if not all(isinstance(data, Dataset) for data in datasets):
            raise TypeError("Multiple files must contain channel datasets, not SMPS data")
        names = set(datasets[0].channels)
        if any(set(data.channels) != names for data in datasets[1:]):
            raise ValueError("Trace files must contain the same channels")
        _report_trace_overlaps(filepath, [
            np.concatenate([ch.time for ch in data.channels.values()])
            if data.channels else np.array([]) for data in datasets
        ])
        channels = {}
        for name in datasets[0].channels:
            frame = pd.DataFrame({
                "time": np.concatenate([data[name].time for data in datasets]),
                "value": np.concatenate([data[name].values for data in datasets]),
            }).drop_duplicates("time", keep="last").sort_values("time")
            channels[name] = Channel(name, frame["time"].to_numpy(), frame["value"].to_numpy())
        return Dataset(channels)
    filepath = Path(filepath)

    with filepath.open("r", encoding="utf-8", errors="replace") as f:
        first_line = f.readline().strip()

    if first_line.startswith("# Export created"):
        return load_processed_ltof(filepath, time_range)

    # SMPS and PTR trace files can both declare a number of header rows.
    # Identify SMPS explicitly by filename before inspecting custom headers.
    if "smps" in filepath.name.lower():
        return load_smps_format(filepath, first_line, time_range)

    # A PTR trace file has a declared header count and a table header
    # containing both Time and unixTime.
    normalized = first_line.lower().replace("\t", " ")
    if "number of header rows" in normalized:
        try:
            read_trace_header(str(filepath))
        except ValueError:
            pass
        else:
            return load_trace_format(filepath, time_range)

    # Fall back to the older generic custom format.
    normalized = first_line.lower().replace(" ", "").replace("\t", "")
    if normalized.startswith("numberofheaderrows"):
        return _load_custom_format(filepath, first_line, time_range)

    if filepath.name.startswith("AP"):
        return _load_ap_format(filepath, time_range)

    return _load_normal_format(filepath, time_range)


def load_processed_ltof(filepath, time_range=None):
    """Load processed LToF CSV values unchanged, using its shared UTC clock.

    Metadata lines start with '#'; the first column is 'time'. Read in
    chunks so a run window does not require keeping the entire campaign.
    """
    frames = []
    for frame in pd.read_csv(filepath, comment="#", chunksize=2000):
        if frame.columns[0] != "time":
            raise ValueError("Processed LToF CSV must start with a 'time' column")
        times = _timestamps_to_unix_ms(frame.iloc[:, 0])
        mask = np.isfinite(times) & _range_mask(times, time_range)
        selected = frame.loc[mask].copy()
        selected["time"] = times[mask]
        frames.append(selected)
    if not frames:
        raise ValueError("Processed LToF CSV contains no data rows")
    frame = pd.concat(frames, ignore_index=True)
    times = frame.iloc[:, 0].to_numpy(dtype=float)
    return Dataset({str(name): Channel(str(name), times,
                    pd.to_numeric(frame[name], errors="coerce").to_numpy(dtype=float))
                    for name in frame.columns[1:]})


def load_ltof_sa(filepath, time_range=None):
    """Read the preliminary LToF sulfuric acid export on the UTC clock."""
    columns = ["date", "SA_monomer", "SA_total"]
    with Path(filepath).open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.split() == columns:
                break
        else:
            raise ValueError(f"Missing LToF sulfuric acid column header in {filepath}")
        frame = pd.read_csv(stream, sep=r"\s+", header=None, names=columns)
    times = _timestamps_to_unix_ms(frame["date"])
    mask = np.isfinite(times) & _range_mask(times, time_range)
    return Dataset({name: Channel(name, times[mask],
                    pd.to_numeric(frame.loc[mask, name], errors="coerce").to_numpy(dtype=float))
                    for name in columns[1:]})


def _load_normal_format(filepath, time_range=None):
    df = pd.read_csv(filepath)
    channels = {}
    print("loading normal format data from", filepath)

    # pairing columns as (time, value).
    for i in range(0, len(df.columns) - 1, 2):
        time_raw = pd.to_numeric(df.iloc[:, i], errors="coerce").to_numpy(float)
        values = pd.to_numeric(df.iloc[:, i + 1], errors="coerce").to_numpy(float)

        valid_time = np.isfinite(time_raw)
        time_vals = time_raw[valid_time]
        data_vals = values[valid_time]

        mask = _range_mask(time_vals, time_range)
        name = str(df.columns[i + 1])
        channels[name] = Channel(name, time_vals[mask], data_vals[mask])

    return Dataset(channels)


def _read_header_names(lines, header_line_index):
    return [x.strip() for x in lines[header_line_index].split(",")]


def _load_custom_format(filepath, first_line, time_range=None):
    n_header = int(first_line.split(":", 1)[1].strip())
    lines = filepath.read_text(encoding="utf-8", errors="replace").splitlines()
    col_names = _read_header_names(lines, n_header - 1)  # Julia is 1-based.

    print(f"Loading custom format data from {filepath}")

    df = pd.read_csv(
        filepath,
        header=None,
        skiprows=n_header,
        names=col_names,
        na_values=["NaN"],
    )

    time_ms = _timestamps_to_unix_ms(df.iloc[:, 0], preferred_format="%Y-%m-%d %H:%M:%S")

    mask = _range_mask(time_ms, time_range) & np.isfinite(time_ms)
    channels = {}
    for name in col_names[1:]:
        values = pd.to_numeric(df[name], errors="coerce").to_numpy(float)
        channels[name] = Channel(name, time_ms[mask], values[mask])
    return Dataset(channels)


def _load_ap_format(filepath, time_range=None):
    df = pd.read_csv(filepath)
    time_ms = _timestamps_to_unix_ms(df.iloc[:, 0], preferred_format="%Y-%m-%d %H:%M:%S.%f")
    print(f"Loading AP format data from {filepath}")

    mask = _range_mask(time_ms, time_range) & np.isfinite(time_ms)
    channels = {}
    for name in df.columns[1:]:
        values = pd.to_numeric(df[name], errors="coerce").to_numpy(float)
        channels[str(name)] = Channel(str(name), time_ms[mask], values[mask])
    return Dataset(channels)

def load_smps_format(filepath, first_line=None, time_range=None):
    """Load SMPS CSV format.

    Expected file structure:
    - first line contains something like "...: N"
      where N is the number of header lines before the column-name line.
    - column-name line is line N+1 in Julia 1-based indexing.
    - first column is unix time in seconds.
    - remaining columns are diameter-bin names and must parse as floats.
    """
    filepath = Path(filepath)
    print(f"Loading SMPS data from {filepath}")

    if first_line is None:
        with filepath.open("r", encoding="utf-8", errors="replace") as f:
            first_line = f.readline()

    try:
        n_header = int(first_line.split(":", 1)[1].strip())
    except Exception as exc:
        raise ValueError(
            f"Could not parse SMPS header count from first line: {first_line!r}"
        ) from exc

    lines_all = filepath.read_text(encoding="utf-8", errors="replace").splitlines()

    try:
        header_line = lines_all[n_header]
    except IndexError as exc:
        raise ValueError(
            f"SMPS file does not contain expected header line at index {n_header}"
        ) from exc

    col_names = [x.strip() for x in header_line.split(",")]
    n_cols = len(col_names)

    if n_cols < 2:
        raise ValueError("SMPS file must contain time column plus at least one diameter bin")

    df = pd.read_csv(
        filepath,
        header=None,
        skiprows=n_header + 1,
        usecols=range(n_cols),
        na_values=["NaN", "nan", ""],
    )

    df.columns = col_names

    time_col = col_names[0]
    raw_time = pd.to_numeric(df[time_col], errors="coerce").to_numpy(dtype=float)

    timestamps = np.asarray(
        [_unix_seconds_to_datetime(t) for t in raw_time],
        dtype=object,
    )

    mask = _filter_time_range_dt(timestamps, time_range)
    timestamps = timestamps[mask]

    bin_names = col_names[1:]

    try:
        diameters = np.asarray([float(name.strip()) for name in bin_names], dtype=float)
    except Exception as exc:
        raise ValueError(
            "Could not parse SMPS diameter bin names as floats. "
            f"Got bin names: {bin_names[:10]}..."
        ) from exc

    mat = df[bin_names].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    # Apply time mask.
    mat = mat[mask, :]

    return SMPSData("SMPS", timestamps, diameters, mat)


##########################################
# data loading for composition and trace files
##########################################
try:
    from . import config as cfg
except Exception:
    class cfg:
        ADDUCT_PRIORITY = {"NH3H+": 0, "H+": 1, "": 2}

# Ion/adduct masses to subtract from the exported Mass column
# Your examples suggest Mass includes the ion/adduct.
ELEMENT_MASSES = {
    "H": 1.00782503223,   "H(2)":  2.01410177812,
    "C": 12.0,            "C(13)": 13.00335483507,
    "N": 14.00307400443,  "N(15)": 15.00010889889,
    "O": 15.99491461957,  "O(18)": 17.99915961286,
    "S": 31.9720711744,   "S(34)": 33.967867004,
    "P": 30.97376199842,  "F": 18.99840316273,
    "Cl": 34.968852682,   "Cl(37)": 36.965902602,
    "Br": 78.9183376,     "I": 126.9044719,
}

_TOKEN_RE = re.compile(r"([A-Z][a-z]?)(\(\d+\))?(\d*)")

def split_sumformula(sumformula: str) -> Tuple[str, str]:
    """
    Split something like:
        CH2O.H+       -> ("CH2O", "H+")
        C2H2O.NH3H+   -> ("C2H2O", "NH3H+")
        C10H16O2      -> ("C10H16O2", "")
    """
    s = str(sumformula).strip()
    if "." not in s:
        return s, ""
    compound, adduct = s.split(".", 1)
    return compound.strip(), adduct.strip()

def element_counts(formula: str) -> dict:
    """'C(13)C9H16O3' -> {'C(13)': 1, 'C': 9, 'H': 16, 'O': 3}"""
    s = str(formula).strip()
    counts, pos = {}, 0
    for m in _TOKEN_RE.finditer(s):
        if m.start() != pos:
            raise ValueError(f"Cannot parse {formula!r} at {pos}")
        pos = m.end()
        sym, iso, num = m.groups()
        token = f"{sym}{iso}" if iso else sym
        counts[token] = counts.get(token, 0) + (int(num) if num else 1)
    if pos != len(s):
        raise ValueError(f"Cannot parse {formula!r} at {pos}")
    return counts


def exact_mass(formula: str) -> float:
    total = 0.0
    for token, n in element_counts(formula).items():
        if token not in ELEMENT_MASSES:
            return np.nan
        total += ELEMENT_MASSES[token] * n
    return total


def nominal_mass(formula: str) -> float:
    """Sum constituent isotope mass numbers, rather than rounding total mass."""
    total = 0
    for token, n in element_counts(formula).items():
        if token not in ELEMENT_MASSES:
            return np.nan
        total += round(ELEMENT_MASSES[token]) * n
    return total


def _element_total(counts: dict, symbol: str) -> int:
    """Sum an element across isotopes: 'C' matches 'C' and 'C(13)'."""
    return sum(n for t, n in counts.items()
               if t == symbol or t.startswith(f"{symbol}("))@dataclass

def oxygen_to_carbon_ratio(formula: str) -> float:
    """
    Calculate O:C ratio from the neutral compound formula.
    Returns NaN if C=0.
    """
    counts = element_counts(formula)
    c = counts.get("C", 0)
    o = counts.get("O", 0)

    if c == 0:
        return np.nan

    return o / c

def oxygen_count(formula: str) -> float:
    """
    Number of oxygen atoms in the neutral compound formula.
    Returns NaN if the formula cannot be parsed at all.
    """
    counts = element_counts(formula)
    if not counts:
        return np.nan
    return float(counts.get("O", 0))

def _ensure_datetimes(time_range: Tuple[datetime, datetime]) -> Tuple[datetime, datetime]:
    """Validate a UTC time range represented by naive datetime objects."""
    if (not isinstance(time_range, tuple)) or len(time_range) != 2:
        raise TypeError("time_range must be a tuple of two datetime objects")
    t0, t1 = time_range
    if not isinstance(t0, datetime) or not isinstance(t1, datetime):
        raise TypeError("time_range must contain datetime objects only")
    if t0.tzinfo is not None or t1.tzinfo is not None:
        raise ValueError("Use timezone-naive datetime objects; CLOUD18 times are UTC.")
    return t0, t1


def _as_unix_seconds(dt: datetime) -> float:
    """Convert a naive UTC datetime to Unix seconds."""
    return calendar.timegm(dt.utctimetuple()) + dt.microsecond / 1_000_000.0

def _detect_and_skip_header_rows(path: str) -> int:
    n_header_rows = 0
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        line = f.readline()
        if not line:
            return 0
        low = line.strip().lower()
        if "number of header rows" in low:
            tokens = re.split(r"[:\t, ]+", low)
            for token in reversed(tokens):
                try:
                    n_header_rows = int(float(token))
                    break
                except Exception:
                    continue
    return n_header_rows


def _detect_delimiter(path: str) -> str:
    skiprows = _detect_and_skip_header_rows(path)
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for _ in range(skiprows):
            f.readline()
        header = f.readline()
    tabs = header.count("\t")
    commas = header.count(",")
    return "\t" if tabs > commas else ","


def _read_table_with_header_skip(path: str) -> pd.DataFrame:
    skiprows = _detect_and_skip_header_rows(path)
    sep = _detect_delimiter(path)
    return pd.read_csv(path, skiprows=skiprows, sep=sep, engine="c")


def read_composition_table(path: str, available: Optional[Iterable[str]] = None) -> pd.DataFrame:
    from .prepared import PreparedSource, read_prepared_composition
    if isinstance(path, PreparedSource):
        return read_prepared_composition(path, available)
    df = _read_table_with_header_skip(path)
    df.columns = [c.strip() for c in df.columns]
    colmap = {c.lower(): c for c in df.columns}

    if "sumformula" not in colmap or "mass" not in colmap:
        raise ValueError(
            f"Composition file must contain 'SumFormula' and 'Mass'. "
            f"Found: {df.columns.tolist()}"
        )

    out = df[[colmap["sumformula"], colmap["mass"]]].copy()
    out.columns = ["SumFormula", "Mass"]

    out["SumFormula"] = out["SumFormula"].astype(str).str.strip()
    out["Mass"] = pd.to_numeric(out["Mass"], errors="coerce")
    out = out.dropna(subset=["SumFormula", "Mass"])

    # Keep only ions the trace file can actually provide, so dedup never
    # discards a compound whose preferred adduct has no trace column.
    if available is not None:
        out = out[out["SumFormula"].isin(set(available))]
        if out.empty:
            raise RuntimeError("No composition SumFormula matches any trace column.")

    # Split e.g. CH2O.H+ -> CH2O + H+
    split = out["SumFormula"].apply(split_sumformula)
    out["CompoundFormula"] = split.apply(lambda x: x[0])
    out["Adduct"] = split.apply(lambda x: x[1])

    # Subtract adduct mass to get neutral compound mass
    out["NeutralMass"] = out["CompoundFormula"].apply(exact_mass)

    # O:C ratio from neutral compound formula
    out["OC"] = out["CompoundFormula"].apply(oxygen_to_carbon_ratio)

    # Number of oxygen atoms (for discrete coloring)
    out["On"] = out["CompoundFormula"].apply(oxygen_count)

    # Keep all adducted ions that are present in the trace file.
    # Selection/deduplication is deliberately left to the analysis module
    # that consumes this table (e.g. MD plot vs. time-trace analysis).

    print(df.head())

    return out


def select_preferred_adducts(
    df: pd.DataFrame,
    priority: Optional[dict] = None,
) -> pd.DataFrame:
    """
    Select one adduct per neutral compound using an explicit priority order.

    This reproduces the previous MD-plot behavior: among the adducts that
    are present in the already-filtered composition table, prefer NH3H+,
    then H+, then the neutral entry, unless a different priority mapping
    is supplied.

    Parameters
    ----------
    df:
        Composition table returned by ``read_composition_table``.
    priority:
        Mapping ``adduct -> priority`` where lower numbers are preferred.
        If omitted, ``config.ADDUCT_PRIORITY`` is used.

    Returns
    -------
    pd.DataFrame
        A copy containing one row per ``CompoundFormula``.
    """
    required = {"CompoundFormula", "Adduct"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(
            "Composition table is missing required columns: "
            + ", ".join(sorted(missing))
        )

    if priority is None:
        priority = getattr(
            cfg,
            "ADDUCT_PRIORITY",
            {"NH3H+": 0, "H+": 1, "": 2},
        )

    out = df.copy()
    out["_prio"] = out["Adduct"].map(priority).fillna(99)

    return (
        out.sort_values(["CompoundFormula", "_prio"])
        .drop_duplicates("CompoundFormula", keep="first")
        .drop(columns="_prio")
    )


def filter_adducts(
    df: pd.DataFrame,
    adducts: Optional[Iterable[str]] = None,
) -> pd.DataFrame:
    """
    Keep only explicitly requested adducts.

    ``Adduct`` values are stored without the leading dot, e.g. ``NH3H+``
    or ``H+``. Passing ``None`` returns an unchanged copy.
    """
    if adducts is None:
        return df.copy()

    requested = {str(a).lstrip(".").strip() for a in adducts}
    if "Adduct" not in df.columns:
        raise ValueError("Composition table does not contain an 'Adduct' column.")

    return df[df["Adduct"].isin(requested)].copy()


def read_trace_header(path: str) -> dict:
    from .prepared import PreparedSource, prepared_channel_info
    if isinstance(path, PreparedSource):
        return dict(time_col="Time", unix_col="unixTime",
                    intensity_cols=list(prepared_channel_info(path)), sep=None, skiprows=0)
    # Some CLOUD exports undercount multiline comments in their declared header.
    # Locate the actual trace table rather than treating a comment as its header.
    import csv
    with open(path, encoding="utf-8-sig") as stream:
        for skiprows, line in enumerate(stream):
            for sep in ("\t", ","):
                names = [name.strip().lower() for name in next(csv.reader([line], delimiter=sep))]
                if "time" in names and "unixtime" in names:
                    break
            else:
                continue
            break
        else:
            raise ValueError("Trace file must contain 'Time' and 'unixTime' columns.")
    df0 = pd.read_csv(path, skiprows=skiprows, sep=sep, engine="c", nrows=0)
    cols = [c.strip() for c in df0.columns]
    colmap = {c.lower(): c for c in cols}
    if "time" not in colmap or "unixtime" not in colmap:
        raise ValueError("Trace file must contain 'Time' and 'unixTime' columns.")
    time_col = colmap["time"]
    unix_col = colmap["unixtime"]
    intensity_cols = [c for c in cols if c not in {time_col, unix_col}]
    return {
        "time_col": time_col,
        "unix_col": unix_col,
        "intensity_cols": intensity_cols,
        "sep": sep,
        "skiprows": skiprows,
    }


def load_trace_format(filepath: str | Path, time_range=None):
    """Load a PTR trace export as a normal Dataset.

    The trace header is detected using ``read_trace_header``. Trace
    ``unixTime`` values are seconds since the Unix epoch and are converted
    to milliseconds because Channel.time uses milliseconds.
    """
    filepath = Path(filepath)
    print(f"Loading trace data from {filepath}")

    header = read_trace_header(str(filepath))
    unix_col = header["unix_col"]
    intensity_cols = header["intensity_cols"]

    df = pd.read_csv(
        filepath,
        skiprows=header["skiprows"],
        sep=header["sep"],
        engine="c",
        usecols=[unix_col] + intensity_cols,
        na_values=["NaN", "nan", ""],
    )

    unix_seconds = pd.to_numeric(
        df[unix_col], errors="coerce"
    ).to_numpy(dtype=float)

    time_ms = unix_seconds * 1000.0

    mask = np.isfinite(time_ms)
    if time_range is not None:
        mask &= _range_mask(time_ms, time_range)

    channels = {}
    for name in intensity_cols:
        values = pd.to_numeric(
            df[name], errors="coerce"
        ).to_numpy(dtype=float)

        channels[str(name)] = Channel(
            str(name),
            time_ms[mask],
            values[mask],
        )

    print(
        f"Loaded {len(channels)} trace channels "
        f"with {int(np.count_nonzero(mask))} time points"
    )

    return Dataset(channels)


def read_trace_table(path: str) -> pd.DataFrame:
    header = read_trace_header(path)
    df = pd.read_csv(
        path,
        skiprows=header["skiprows"],
        sep=header["sep"],
        engine="c",
    )
    print(df.head())

    df[header["unix_col"]] = pd.to_numeric(df[header["unix_col"]], errors="coerce")
    for c in header["intensity_cols"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    df = df.dropna(subset=[header["unix_col"]])
    return df

def read_trace_timeseries(
    path: str,
    compounds: List[str],
    time_range: Tuple[datetime, datetime],
    chunksize: int = 200_000,
) -> pd.DataFrame:
    """
    Load selected compound time traces inside a requested time window.

    path may be a single file or a nonempty list/tuple. Multiple files are
    sorted by timestamp; at overlapping timestamps the last listed file wins.

    The trace file is read in chunks and filtered using the ``unixTime``
    column, so the complete trace file does not need to be loaded into memory.
    """
    from .prepared import PreparedSource, read_prepared_traces
    if isinstance(path, PreparedSource):
        return read_prepared_traces(path, compounds, time_range)
    if isinstance(path, (list, tuple)):
        if not path:
            raise ValueError("File list must not be empty")
        frames = [read_trace_timeseries(part, compounds, time_range, chunksize) for part in path]
        normalized = []
        for frame in frames:
            frame = frame.rename(columns={c: {"time": "Time", "unixtime": "unixTime"}.get(c.lower(), c)
                                          for c in frame.columns})
            normalized.append(frame)
        _report_trace_overlaps(path, [frame["unixTime"].to_numpy(dtype=float) * 1000
                                     for frame in normalized])
        return (pd.concat(normalized, ignore_index=True)
                .drop_duplicates("unixTime", keep="last")
                .sort_values("unixTime").reset_index(drop=True))
    if not compounds:
        raise ValueError("compounds must contain at least one compound")

    t0_dt, t1_dt = _ensure_datetimes(time_range)
    if t1_dt < t0_dt:
        raise ValueError("time_range end < start")

    compounds = [str(c).strip() for c in compounds]

    header = read_trace_header(path)
    time_col = header["time_col"]
    unix_col = header["unix_col"]
    available = set(header["intensity_cols"])

    missing = [c for c in compounds if c not in available]
    if missing:
        raise ValueError(
            "The following compounds were not found in the trace file: "
            + ", ".join(missing)
        )

    usecols = [time_col, unix_col] + compounds
    dtype_map = {unix_col: "float64"}
    dtype_map.update({c: "float64" for c in compounds})

    t0s = _as_unix_seconds(t0_dt)
    t1s = _as_unix_seconds(t1_dt)

    chunks = []
    for chunk in pd.read_csv(
        path,
        skiprows=header["skiprows"],
        sep=header["sep"],
        engine="c",
        usecols=usecols,
        chunksize=chunksize,
        dtype=dtype_map,
    ):
        unix = pd.to_numeric(chunk[unix_col], errors="coerce")
        selected = chunk.loc[unix.between(t0s, t1s)].copy()

        if not selected.empty:
            chunks.append(selected)

        if not unix.dropna().empty and unix.max() >= t1s:
            break

    if not chunks:
        return pd.DataFrame(columns=[time_col, unix_col] + compounds)

    out = pd.concat(chunks, ignore_index=True)

    # Use the same authoritative clock as load_trace_format. Parsing the text
    # column can discard valid rows when fractional seconds vary between rows.
    out[time_col] = pd.to_datetime(out[unix_col].to_numpy(dtype=float) * 1000, unit="ms")

    return out.sort_values(unix_col).reset_index(drop=True)

def classical_mass_defect(m: Iterable[float]):
    """
    Classic MD only: MD = m - round(m)
    Returns (nominal_mass_array, defect_array)
    """
    m = np.asarray(m, dtype=float)
    nominal = np.rint(m).astype(int)
    defect = m - nominal
    return nominal, defect
def aggregate_window_unix_dt(
        df_tr: pd.DataFrame,
        t0_dt: datetime,
        t1_dt: datetime,
        clip_neg: bool = False,
    ) -> pd.Series:
    colmap = {c.lower(): c for c in df_tr.columns}
    time_col = colmap["time"]
    unix_col = colmap["unixtime"]
    intensity_cols = [c for c in df_tr.columns if c not in {time_col, unix_col}]
    t0s = _as_unix_seconds(t0_dt)
    t1s = _as_unix_seconds(t1_dt)
    sel = df_tr[(df_tr[unix_col] >= t0s) & (df_tr[unix_col] <= t1s)]
    if sel.empty:
        return pd.Series(dtype=float)
    if clip_neg:
        sel = sel.copy()
        sel[intensity_cols] = sel[intensity_cols].clip(lower=0)
    return sel[intensity_cols].mean(axis=0)


def aggregate_window_streaming(
    trace_path: str,
    t0_dt: datetime,
    t1_dt: datetime,
    formulas: List[str],
    clip_neg: bool = False,
    assume_sorted_unix: bool = True,
    chunksize: int = 200_000,
    skiprows: Optional[int] = None,
    sep: Optional[str] = None,
) -> pd.Series:
    """
    Aggregate trace intensities inside a time window without loading the full CSV.

    The trace file can be very large, so this function reads it in chunks and
    only keeps rows whose ``unixTime`` lies inside ``[t0_dt, t1_dt]``. The
    returned series is indexed by ``formulas`` and contains the aggregated
    intensity for each compound column.

    Workflow:
    - detect the trace file header layout and delimiter
    - read the ``unixTime`` column plus the requested compound columns in chunks
    - filter each chunk to the requested time window
    - optionally clip negative intensities to zero
    - accumulate the mean intensity across all selected rows

    Parameters
    ----------
    trace_path:
        Path to the trace CSV/TXT file.
    t0_dt, t1_dt:
        Start and end of the aggregation window.
    formulas:
        Compound columns to aggregate.
    clip_neg:
        If True, negative values are clipped to zero before aggregation.
    assume_sorted_unix:
        If True, stop scanning once the file is past the end of the window.
    chunksize:
        Number of rows to read per chunk.
    skiprows, sep:
        Optional header settings; if omitted they are detected automatically.
    """
    if skiprows is None:
        skiprows = _detect_and_skip_header_rows(trace_path)
    if sep is None:
        sep = _detect_delimiter(trace_path)

    header = read_trace_header(trace_path)
    unix_col = header["unix_col"]

    # Read only the timestamp column and the compounds we care about.
    usecols = [unix_col] + formulas
    dtype_map = {unix_col: "float64"}
    dtype_map.update({f: "float64" for f in formulas})

    # Convert the datetime window to unix seconds for numeric comparison.
    t0s = _as_unix_seconds(t0_dt)
    t1s = _as_unix_seconds(t1_dt)

    acc = None
    rows_in_window = 0

    # To support early stopping, we read the unixTime column separately so we
    # can inspect each chunk's bounds before processing the intensity columns.
    unix_usecols = [unix_col]  # small
    for chunk_unix, chunk in zip(
        pd.read_csv(
            trace_path, skiprows=skiprows, sep=sep, engine="c",
            usecols=unix_usecols, chunksize=chunksize, dtype={unix_col: "float64"}
        ),
        pd.read_csv(
            trace_path, skiprows=skiprows, sep=sep, engine="c",
            usecols=usecols, chunksize=chunksize, dtype=dtype_map
        )
    ):
        # Chunk bounds tell us whether this chunk is entirely before or after
        # the requested window when the file is sorted by time.
        min_u = float(chunk_unix[unix_col].min())
        max_u = float(chunk_unix[unix_col].max())

        # Keep only rows inside the requested time window.
        chunk = chunk[pd.to_numeric(chunk[unix_col], errors="coerce").between(t0s, t1s)]
        if not chunk.empty:
            # Optionally suppress negative intensities before aggregating.
            if clip_neg:
                chunk[formulas] = chunk[formulas].clip(lower=0)

            # Accumulate the column-wise sum for this chunk. The mean is
            # computed once at the end so chunk boundaries do not bias it.
            chunk_sum = chunk[formulas].sum(axis=0)
            if acc is None:
                acc = chunk_sum
            else:
                acc = acc.add(chunk_sum, fill_value=0.0)
            rows_in_window += len(chunk)

        # Stop early once the file has moved past the end of the time window.
        if assume_sorted_unix and max_u >= t1s:
            break
        # Skip chunks that are entirely before the window.
        if assume_sorted_unix and max_u < t0s:
            continue
        # If unsorted, we keep scanning all chunks.

    if acc is None:
        return pd.Series(index=formulas, dtype=float)

    acc = acc / max(rows_in_window, 1)

    print(acc.head(15))

    return acc.reindex(formulas)
