"""Read JURASSIC ASCII result files and prepare chart/table data."""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np

COLUMN = re.compile(r"^#\s*\$(\d+)\s*=\s*(.+)$")


def read_table(path, limit=10000):
    path = Path(path)
    if not path.exists(): raise ValueError(f"Missing result file: {path.name}")
    columns = []
    with path.open("r", errors="replace") as f:
        for line in f:
            m = COLUMN.match(line)
            if m: columns.append(m[2].strip())
    try:
        from itertools import islice
        with path.open("r", errors="replace") as f:
            lines = (line for line in f if line.strip() and not line.lstrip().startswith("#"))
            data = np.loadtxt(islice(lines, limit), ndmin=2)
    except (OSError, ValueError) as exc:
        raise ValueError(f"Could not read {path.name}: {exc}") from exc
    if data.size == 0 or data.ndim != 2: raise ValueError(f"No numeric rows in {path.name}")
    if not np.isfinite(data).all(): raise ValueError(f"Non-finite values in {path.name}")
    return data, columns


def summary(path, channels):
    data, headers = read_table(path)
    expected = 10 + 2 * len(channels)
    if data.shape[1] != expected:
        raise ValueError(f"Unexpected number of columns: {data.shape[1]} (expected {expected})")
    return {"rows": int(data.shape[0]), "columns": int(data.shape[1]), "headers": headers,
            "value_min": float(data[:,10:10+len(channels)].min()),
            "value_max": float(data[:,10:10+len(channels)].max()),
            "transmittance_min": float(data[:,10+len(channels):].min()),
            "transmittance_max": float(data[:,10+len(channels):].max())}


def chart(path, geometry, channels, metric="radiance", max_rows=1000):
    data, headers = read_table(path, limit=max_rows)
    nd = len(channels)
    if data.shape[1] != 10 + 2*nd: raise ValueError("Column count does not match selected channels")
    if metric not in ("radiance", "transmittance"): raise ValueError("Unknown chart quantity")
    xlabel, xidx = {"nadir": ("View-point latitude (°)", 6),
                    "limb": ("Tangent altitude (km)", 7),
                    "zenith": ("View-point latitude (°)", 6)}[geometry]
    ylabel = "Transmittance (–)" if metric == "transmittance" else (headers[10] if len(headers)>10 else "Radiance / brightness temperature")
    idx = 10+nd if metric == "transmittance" else 10
    geometry_coords = data[:,xidx].tolist()
    if geometry == "limb":
        # Altitude is the vertical coordinate in atmospheric-science profiles.
        # Each channel has its own horizontal values, so expose trace-level x.
        traces = [{"name": f"{ch} cm⁻¹", "x": data[:,idx+i].tolist(),
                   "y": geometry_coords} for i, ch in enumerate(channels)]
        xlabel, ylabel = ylabel, xlabel
    else:
        traces = [{"name": f"{ch} cm⁻¹", "y": data[:,idx+i].tolist()}
                  for i, ch in enumerate(channels)]
    return {"x": geometry_coords, "xlabel": xlabel, "ylabel": ylabel,
            "traces": traces, "headers": headers, "metric": metric}


def rows_preview(path, max_rows=40):
    data, headers = read_table(path, limit=max_rows)
    return {"headers": headers or [f"Column {i+1}" for i in range(data.shape[1])],
            "rows": [[float(v) for v in row] for row in data], "preview_rows": len(data)}


def atmospheric_chart(path, gases):
    data, headers = read_table(path, limit=2000)
    if data.shape[1] < 6: raise ValueError("Invalid atmospheric profile")
    traces = [
        {"name":"Temperature (K)","x":data[:,5].tolist(),"y":data[:,1].tolist(),"type":"temperature"},
        {"name":"Pressure (hPa)","x":data[:,4].tolist(),"y":data[:,1].tolist(),"type":"pressure"},
    ]
    for i, gas in enumerate(gases):
        if 6+i < data.shape[1]:
            traces.append({"name":f"{gas} mixing ratio", "x":data[:,6+i].tolist(), "y":data[:,1].tolist(),"type":"gas"})
    return {"traces": traces, "xlabel":"Value", "ylabel":"Altitude (km)", "headers":headers}


def kernel_heatmap(path, quantity="TEMPERATURE", max_rows=110, max_altitudes=150):
    """Create a sampled heatmap from the ASCII kernel matrix's 13-column format."""
    from collections import defaultdict
    values = defaultdict(dict)
    altitudes = set()
    with Path(path).open("r", errors="replace") as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"): continue
            fields = line.split()
            if len(fields) != 13 or fields[7] != quantity: continue
            try:
                measurement = int(fields[0]); altitude = float(fields[9]); sensitivity = float(fields[12])
            except ValueError: continue
            if measurement >= max_rows or not np.isfinite(sensitivity): continue
            altitudes.add(altitude)
            values[measurement][altitude] = sensitivity
    heights = sorted(altitudes)[:max_altitudes]
    indexes = sorted(values)
    if not heights or not indexes: raise ValueError("No kernel entries for " + quantity)
    return {"x": heights, "y": indexes,
            "z": [[values[i].get(z) for z in heights] for i in indexes],
            "xlabel":"Altitude (km)","ylabel":"Measurement index", "quantity":quantity}


def kernel_choices(path):
    """Discover the available Jacobians without loading the matrix into memory."""
    from collections import defaultdict
    measurements = defaultdict(set)
    quantities = set()
    with Path(path).open("r", errors="replace") as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"): continue
            fields = line.split()
            if len(fields) != 13: continue
            try:
                index = int(fields[0])
                channel = float(fields[1])
                altitude = float(fields[9])
                value = float(fields[12])
            except ValueError:
                continue
            if index < 0 or not all(np.isfinite(v) for v in (channel, altitude, value)):
                continue
            quantity = fields[7]
            if not re.fullmatch(r"[A-Za-z0-9_]{1,60}", quantity): continue
            quantities.add(quantity)
            measurements[f"{channel:.4f}"].add(index)
    if not measurements or not quantities:
        raise ValueError("No valid Jacobian entries in kernel.tab")
    order = {"TEMPERATURE": 0, "PRESSURE": 1}
    return {"quantities": sorted(quantities, key=lambda q: (order.get(q, 2), q)),
            "channels": sorted(measurements, key=float),
            "observations": {channel: sorted(indices) for channel, indices in measurements.items()}}


def kernel_selection(options, quantity=None, channel=None, observation=None):
    """Validate requested quantities, channels, and measurement indices."""
    quantity = quantity or ("TEMPERATURE" if "TEMPERATURE" in options["quantities"]
                            else options["quantities"][0])
    channel = channel or options["channels"][0]
    if quantity not in options["quantities"]:
        raise ValueError("Unknown Jacobian quantity")
    if channel not in options["observations"]:
        raise ValueError("Unknown Jacobian channel")
    if observation is None or observation == "":
        observation = options["observations"][channel][0]
    try:
        observation = int(observation)
    except (TypeError, ValueError) as exc:
        raise ValueError("Invalid measurement index") from exc
    if observation not in options["observations"][channel]:
        raise ValueError("Measurement index unavailable for this channel")
    return quantity, channel, observation


def kernel_profile(path, quantity="TEMPERATURE", channel=None, observation=None, output="radiance"):
    """Return a vertical Jacobian line profile: x=sensitivity, y=atmospheric height.

    Index in column 1 is the *measurement-space* index, not necessarily the
    observation number when a simulation has multiple spectral channels.
    """
    options = kernel_choices(path)
    quantity, channel, observation = kernel_selection(options, quantity, channel, observation)
    values = {}
    with Path(path).open("r", errors="replace") as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"): continue
            f = line.split()
            if len(f) != 13 or f[7] != quantity: continue
            try:
                i = int(f[0]); ch = float(f[1]); z = float(f[9]); x = float(f[12])
            except ValueError:
                continue
            if i == observation and f"{ch:.4f}" == channel and np.isfinite(z) and np.isfinite(x):
                values[z] = x
    if not values:
        raise ValueError(f"No Jacobian values for {quantity} at {channel} cm⁻¹, measurement {observation}")
    heights = sorted(values)
    # Units: output radiance or brightness temperature per input-model unit.
    state_units = {"TEMPERATURE": "K", "PRESSURE": "hPa"}
    if quantity.startswith("EXTINCT_WINDOW_"):
        unit = "km⁻¹"
    else:
        unit = state_units.get(quantity, "volume mixing ratio")
    value_name = "Brightness temperature" if output == "bbt" else "Radiance"
    xlabel = f"∂{value_name}/∂{quantity} (per {unit}; JURASSIC units)"
    return {"xlabel": xlabel, "ylabel": "Atmospheric altitude (km)",
            "quantity": quantity, "channel": channel, "observation": observation,
            "metric": "kernel", "traces": [{"name": f"{quantity} · {channel} cm⁻¹ · measurement {observation}",
                                       "x": [values[z] for z in heights], "y": heights}]}
