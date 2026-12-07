"""Constrained control-file parsing and generation. No arbitrary path directives."""
from __future__ import annotations
import math
import re
from pathlib import Path
from .settings import SETTINGS

KEY = re.compile(r"^([A-Za-z][A-Za-z0-9_]*(?:\[(?:\d+|\*)\])?)\s*=\s*(.*?)\s*$")
GEOMETRY_KEYS = ("T0", "T1", "DT", "OBSZ", "LAT0", "LAT1", "DLAT",
                 "Z0", "Z1", "DZ", "VPZ", "THETA0", "THETA1", "DTHETA")
CLIM_GRID_KEYS = ("CLIM_Z0", "CLIM_Z1", "CLIM_DZ", "CLIM_LAT", "CLIM_ZSURF")
MANAGED = re.compile(r"^(?:NG|ND|TBLBASE|TBLFMT|EMITTER\[\d+\]|NU\[\d+\]|RETQ_Z(?:MIN|MAX)\[\d+\]|WRITE_BBT|FORMOD|RAYDS|RAYDZ|REFRAC|" + "|".join(GEOMETRY_KEYS + ("CLIM_FILE",) + CLIM_GRID_KEYS) + r")$")
ALLOWED_IMPORT = re.compile(r"^(?:NG|ND|TBLBASE|EMITTER\[\d+\]|NU\[\d+\]|WRITE_BBT|FORMOD|RAYDS|RAYDZ|REFRAC|" + "|".join(GEOMETRY_KEYS + CLIM_GRID_KEYS) + r")$")

# Defaults match the JURASSIC nadir.c, limb.c and zenith.c executables.
GEOMETRY_DEFAULTS = {
    "nadir": {"T0": 0, "T1": 0, "DT": 1, "OBSZ": 700,
              "LAT0": -8.01, "LAT1": 8.01, "DLAT": 0.18},
    "limb": {"T0": 0, "T1": 0, "DT": 1, "OBSZ": 780,
             "Z0": 3, "Z1": 68, "DZ": 1},
    "zenith": {"T0": 0, "T1": 0, "DT": 1, "OBSZ": 0, "VPZ": 700,
               "THETA0": -90, "THETA1": 90, "DTHETA": 3},
}

# Only these checked-in JuMACS files can be selected; never accept arbitrary paths.
JUMACS_FILES = {
    "emac": "jumacs_emac_refd1_1985-2014_5deg_1km.nc",
    "geosccm": "jumacs_geosccm_refd1_1985-2014_5deg_1km.nc",
    "waccmx": "jumacs_waccmx_1985-2014_5deg_1km.nc",
}
CLIM_DEFAULTS = {"CLIM_Z0": 0, "CLIM_Z1": 90, "CLIM_DZ": 1,
                 "CLIM_LAT": 0, "CLIM_ZSURF": 0}

def normalize_climatology(raw, root=None):
    choice = raw.get("climatology", "built_in")
    if not isinstance(choice, str) or choice not in ("built_in", *JUMACS_FILES):
        raise ValueError("Select a supported climatology")
    if choice != "built_in":
        if root is None:
            raise ValueError("JURASSIC repository path is required for JuMACS")
        data_dir = (Path(root) / "data").resolve()
        selected = data_dir / JUMACS_FILES[choice]
        if selected.is_symlink() or not selected.is_file() or selected.stat().st_size == 0:
            raise ValueError(f"JuMACS dataset not found or empty: {selected}. Check the merged upstream data directory.")
    supplied = raw.get("clim_params", {})
    if not isinstance(supplied, dict) or set(supplied) - set(CLIM_DEFAULTS):
        raise ValueError("Invalid climatology grid parameters")
    p = {}
    for key, default in CLIM_DEFAULTS.items():
        v = supplied.get(key, default)
        if key == "CLIM_ZSURF":
            if isinstance(v, bool) or str(v) not in ("0", "1"):
                raise ValueError("CLIM_ZSURF must be 0 or 1")
            p[key] = int(v)
        elif key == "CLIM_LAT":
            p[key] = as_float(v, -90, 90, key)
        elif key == "CLIM_DZ":
            p[key] = as_float(v, 0.1, 20, key)
        else:
            p[key] = as_float(v, 0, 120, key)
    if p["CLIM_Z1"] <= p["CLIM_Z0"]:
        raise ValueError("CLIM_Z1 must exceed CLIM_Z0")
    # NP is fixed in the C model; bound the profile grid before invoking it.
    levels = int(math.floor((p["CLIM_Z1"] - p["CLIM_Z0"]) / p["CLIM_DZ"] + 1e-9)) + 1
    if levels + (20 if p["CLIM_ZSURF"] else 0) > 250:
        raise ValueError("Climatology grid exceeds the Web Runner 250-level limit")
    return choice, p


GAS = re.compile(r"^[A-Za-z][A-Za-z0-9]{0,15}$")


def parse_ctl(text, imported=False):
    if len(text) > 100_000 or "\x00" in text: raise ValueError("Invalid or oversized control file")
    data = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"): continue
        m = KEY.fullmatch(line)
        if not m:
            if imported: raise ValueError("Invalid control-file syntax")
            continue
        k,v = m.groups()
        if imported and not ALLOWED_IMPORT.fullmatch(k):
            continue  # Never import filesystem paths or unreviewed options
        data.setdefault(k,v)
    return data


def import_form(text):
    x = parse_ctl(text, imported=True)
    if not x: raise ValueError("No supported configuration parameters found")
    def numbered(prefix, n):
        count = min(SETTINGS["max_channels"] if prefix == "NU" else SETTINGS["max_gases"], max(0, int(x.get(n, "0"))))
        return [x[f"{prefix}[{i}]"] for i in range(count) if f"{prefix}[{i}]" in x]
    result = {"gases": numbered("EMITTER", "NG"), "channels": numbered("NU", "ND")}
    result["output"] = "bbt" if x.get("WRITE_BBT", "0") == "1" else "radiance"
    if "FORMOD" in x:
        if x["FORMOD"] not in ("0", "1"):
            raise ValueError("Only EGA (FORMOD=1) and CGA (FORMOD=0) are supported")
        result["formod"] = x["FORMOD"]
    for key in ("RAYDS", "RAYDZ", "REFRAC"):
        if key in x: result[key.lower()] = x[key]
    result["geometry_params"] = {key: x[key] for key in GEOMETRY_KEYS if key in x}
    result["clim_params"] = {key: x[key] for key in CLIM_GRID_KEYS if key in x}
    # The CLIM_FILE path is intentionally never imported from an uploaded .ctl.
    return result


def normalized_channels(channels):
    result = []
    for value in channels:
        try: f = float(value)
        except (ValueError, TypeError): raise ValueError("Channel wavenumbers must be numeric")
        if not math.isfinite(f) or not 100 <= f <= 5000: raise ValueError("Channel wavenumber out of allowed range")
        v = f"{f:.4f}"
        if v not in result: result.append(v)
    return result


def as_float(v, low, high, label):
    try: f = float(v)
    except (ValueError, TypeError): raise ValueError(f"{label} must be a number")
    if not math.isfinite(f) or f < low or f > high:
        raise ValueError(f"{label} must be between {low} and {high}")
    return f



def normalize_geometry(geometry, supplied=None):
    """Validate C geometry controls and prevent oversized ray grids.

    Defaults are the original tool defaults. Values are per-geometry: a leftover
    Z0 from Limb must never reach the Nadir executable.
    """
    defaults = GEOMETRY_DEFAULTS[geometry]
    if supplied is None: supplied = {}
    if not isinstance(supplied, dict):
        raise ValueError("Geometry parameters must be an object")
    if any(key not in defaults for key in supplied):
        raise ValueError("Geometry parameter is not valid for the selected geometry")

    values = {}
    for key, default in defaults.items():
        raw = supplied.get(key, default)
        if key in ("T0", "T1"):
            low, high = -1_000_000_000, 1_000_000_000
        elif key == "DT":
            low, high = 0.001, 31_536_000
        elif key == "OBSZ":
            low, high = (0 if geometry == "zenith" else 1), 2000
        elif key in ("LAT0", "LAT1", "THETA0", "THETA1"):
            low, high = -90, 90
        elif key in ("DLAT", "DTHETA"):
            low, high = 0.001, 180
        elif key in ("Z0", "Z1", "VPZ"):
            low, high = 0, 2000
        elif key == "DZ":
            low, high = 0.001, 200
        else:
            raise AssertionError(f"Unhandled geometry parameter {key}")
        values[key] = as_float(raw, low, high, key)

    def points(start, end, step, description):
        if end < start:
            raise ValueError(f"{description} end must be at least its start")
        # Use a small tolerance for decimal grids such as -8.01:0.18:8.01.
        return int(math.floor((end - start) / step + 1e-9)) + 1

    times = points(values["T0"], values["T1"], values["DT"], "Time range")
    if geometry == "nadir":
        directions = points(values["LAT0"], values["LAT1"], values["DLAT"], "Latitude range")
    elif geometry == "limb":
        directions = points(values["Z0"], values["Z1"], values["DZ"], "Tangent altitude range")
        if values["OBSZ"] <= values["Z1"]:
            raise ValueError("Limb observer altitude (OBSZ) must exceed Z1")
    else:
        directions = points(values["THETA0"], values["THETA1"], values["DTHETA"], "Zenith angle range")
        if values["VPZ"] <= values["OBSZ"]:
            raise ValueError("Zenith view-point altitude (VPZ) must exceed observer altitude (OBSZ)")
    if times * directions > 500:
        raise ValueError(f"Geometry would generate up to {times * directions} rays; the Web Runner limit is 500")
    return values

def normalize(raw, ds, root=None):
    if not isinstance(raw, dict): raise ValueError("Invalid simulation request")
    geo = str(raw.get("geometry", "")).lower()
    if geo not in SETTINGS["geometries"]: raise ValueError("Choose Nadir, Limb or Zenith")
    channels = normalized_channels(raw.get("channels", []))
    gases = list(dict.fromkeys(raw.get("gases", [])))
    if not channels or len(channels) > SETTINGS["max_channels"]: raise ValueError("Select 1–16 spectral channels")
    if not gases or len(gases) > SETTINGS["max_gases"] or any(not GAS.fullmatch(g) for g in gases):
        raise ValueError("Select 1–16 valid gases")
    if any(ch not in ds["channels"] for ch in channels): raise ValueError("A selected channel is not in this dataset")
    if any(not any(gas in ds["channels"][ch]["gases"] for ch in channels) for gas in gases):
        raise ValueError("A selected gas is not listed for the selected channels")
    if any(not ds["channels"][ch]["filter"] for ch in channels): raise ValueError("Missing channel filter file")
    if any(not any(ds["channels"][ch]["gases"].get(g, {}).get("data") for g in gases) for ch in channels):
        raise ValueError("At least one usable gas lookup table is needed for each channel")
    # FORMOD 2 calls an external RFM binary; never silently permit it.
    formod_raw = raw.get("formod", 1)
    if isinstance(formod_raw, bool) or not (
        type(formod_raw) is int or (isinstance(formod_raw, str) and formod_raw in ("0", "1"))
    ) or str(formod_raw) not in ("0", "1"):
        raise ValueError("Choose EGA (FORMOD=1) or CGA (FORMOD=0); external RFM is not configured")
    formod = int(formod_raw)
    output = raw.get("output", "radiance")
    if output not in {"bbt", "radiance"}: raise ValueError("Invalid output quantity")
    rds = as_float(raw.get("rayds", 10), 0.1, 100, "RAYDS")
    rdz = as_float(raw.get("raydz", 0.1), 0.01, 5, "RAYDZ")
    refrac = raw.get("refrac", True)
    if not isinstance(refrac, bool): raise ValueError("Invalid refraction setting")
    kernel = raw.get("kernel", False)
    if not isinstance(kernel, bool): raise ValueError("Invalid kernel setting")
    if kernel and (len(channels)*len(gases) > 20): raise ValueError("Kernel configuration exceeds GUI resource limits")
    geometry_params = normalize_geometry(geo, raw.get("geometry_params"))
    climatology, clim_params = normalize_climatology(raw, root)
    return {"climatology": climatology, "clim_params": clim_params, "geometry_params": geometry_params, "geometry": geo, "dataset": ds["id"], "gases": gases, "channels": channels,
            "output": output, "formod": formod, "rayds": rds, "raydz": rdz, "refrac": refrac, "kernel": kernel}


def make_control(root, parameters, ds):
    geometry = parameters["geometry"]
    example = Path(root) / "projects" / "examples" / geometry / f"{geometry}.ctl"
    if not example.is_file(): raise ValueError(f"Missing upstream example control file: {geometry}")
    raw = example.read_text()
    kept = []
    for line in raw.splitlines():
        match = KEY.fullmatch(line.strip())
        if match and MANAGED.fullmatch(match[1]): continue
        kept.append(line)
    dynamic = ["", "# Web Runner generated values (validated)",
               f"TBLBASE = {ds['prefix']}", f"TBLFMT = {ds.get('format', 1)}",
               f"NG = {len(parameters['gases'])}"]
    dynamic += [f"EMITTER[{i}] = {gas}" for i,gas in enumerate(parameters["gases"])]
    dynamic += [f"RETQ_ZMIN[{i}] = -100\nRETQ_ZMAX[{i}] = 88" for i,_ in enumerate(parameters["gases"])]
    dynamic += [f"ND = {len(parameters['channels'])}"]
    dynamic += [f"NU[{i}] = {channel}" for i,channel in enumerate(parameters["channels"])]
    dynamic += [f"WRITE_BBT = {1 if parameters['output']=='bbt' else 0}",
                f"FORMOD = {parameters.get('formod', 1)}",
                f"RAYDS = {parameters['rayds']:g}", f"RAYDZ = {parameters['raydz']:g}",
                f"REFRAC = {int(parameters['refrac'])}"]
    dynamic += [f"{key} = {value:.12g}" for key, value in
                parameters.get("geometry_params", GEOMETRY_DEFAULTS[geometry]).items()]
    choice = parameters.get("climatology", "built_in")
    if choice == "built_in":
        clim_file = "-"
    else:
        # Never construct a CLIM_FILE from user-provided filenames.
        if choice not in JUMACS_FILES:
            raise ValueError("Unknown JuMACS climatology")
        clim_file = str((Path(root) / "data" / JUMACS_FILES[choice]).resolve())
    dynamic.append(f"CLIM_FILE = {clim_file}")
    dynamic += [f"{key} = {value:.12g}" for key, value in
                parameters.get("clim_params", CLIM_DEFAULTS).items()]
    return "\n".join(kept + dynamic) + "\n"
