"""Discover lookup-table availability from installed or registered datasets."""
from __future__ import annotations
import json
import math
import re
import subprocess
from functools import lru_cache
from pathlib import Path

NETCDF_NAME = re.compile(r"^(?P<family>[A-Za-z][A-Za-z0-9_-]{0,40})_(?P<gas>[A-Za-z][A-Za-z0-9]{0,15})\.nc$")
NETCDF_CHANNEL = re.compile(r"^\s*ubyte\s+tbl_([0-9]{3,5}\.[0-9]{4})\(", re.MULTILINE)

NAME = re.compile(r"^(?P<family>[a-zA-Z][a-zA-Z0-9-]{0,30})_(?P<channel>[0-9]{3,5}\.[0-9]{4})(?:_(?P<gas>[A-Za-z][A-Za-z0-9]{0,15}))?\.(?P<ext>tab|filt)$")


def has_data(path):
    """Basic non-empty-table check, not scientific spectral validation."""
    try:
        with path.open("r", errors="replace") as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith("#"): continue
                cols = line.split()
                if len(cols) >= 3:
                    try:
                        if all(math.isfinite(float(x)) for x in cols[:3]): return True
                    except ValueError: pass
                return False
    except (OSError, UnicodeError): pass
    return False


def scan_family(folder, family, source="Built-in"):
    channels = {}
    for path in sorted(folder.glob(f"{family}_*")):
        match = NAME.fullmatch(path.name)
        if not match or match["family"] != family: continue
        ch = match["channel"]
        item = channels.setdefault(ch, {"gases": {}, "filter": False})
        if match["ext"] == "filt": item["filter"] = path.stat().st_size > 0
        if match["ext"] == "tab" and match["gas"]:
            item["gases"][match["gas"]] = {"data": has_data(path), "bytes": path.stat().st_size}
    return {"id": family, "label": family.title(), "source": source, "channels": channels, "prefix": str((folder / family).resolve())}



@lru_cache(maxsize=256)
def _netcdf_channels_cached(filename, size, mtime_ns):
    """Inspect the NetCDF header only; never load the packed spectral data."""
    try:
        result = subprocess.run(
            ["ncdump", "-h", filename], capture_output=True, text=True,
            timeout=15, check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return ()
    if result.returncode != 0:
        return ()
    return tuple(sorted(set(NETCDF_CHANNEL.findall(result.stdout)), key=float))


def _netcdf_channels(path):
    stat = path.stat()
    return _netcdf_channels_cached(str(path), stat.st_size, stat.st_mtime_ns)


def scan_netcdf_family(folder, family, quality):
    """Discover channel/gas pairs from a read-only NetCDF lookup-table family."""
    # The directory family includes resolution (tria_1cm), but JURASSIC's
    # TBLBASE is the actual filename prefix (tria_CCl4.nc -> tria).
    files = []
    for path in sorted(folder.glob("*.nc")):
        match = NETCDF_NAME.fullmatch(path.name)
        if match and path.is_file():
            files.append((path, match))
    prefixes = {match["family"] for _, match in files}
    if len(prefixes) != 1:
        return None  # Do not silently mix incompatible filename prefixes.
    prefix = prefixes.pop()
    channels = {}
    for path, match in files:
        for channel in _netcdf_channels(path):
            # Packed NetCDF tables are self-contained: no separate .filt file.
            item = channels.setdefault(channel, {"gases": {}, "filter": True})
            item["gases"][match["gas"]] = {"data": True, "bytes": path.stat().st_size}
    if not channels:
        return None
    dataset_id = f"external-{family}-{quality}"
    return {
        "id": dataset_id, "label": f"{family} / {quality} (external NetCDF)",
        "source": "External NetCDF", "format": 3, "channels": channels,
        "prefix": str((folder / prefix).resolve()),
        "filter_embedded": True,
    }


def datasets(app):
    root = Path(app.config["JURASSIC_ROOT"])
    builtins = root / "tests" / "data"
    output = {}
    if builtins.is_dir():
        for path in builtins.iterdir():
            m = NAME.fullmatch(path.name)
            if m and m["family"] not in output:
                fam = m["family"]
                output[fam] = scan_family(builtins, fam)
    # Optional administrator-configured lookup data directory, independent of
    # temporary run outputs. No arbitrary browser-provided filesystem paths.
    external_root = app.config.get("JURASSIC_LUT_ROOT")
    if external_root:
        root_dir = Path(external_root).resolve()
        if root_dir.is_dir():
            for family_dir in sorted(root_dir.iterdir()):
                if not family_dir.is_dir() or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,30}", family_dir.name):
                    continue
                for quality_dir in sorted(family_dir.glob("nc_*")):
                    if not quality_dir.is_dir() or not re.fullmatch(r"nc_1e-\d+", quality_dir.name):
                        continue
                    ds = scan_netcdf_family(quality_dir, family_dir.name, quality_dir.name)
                    if ds is not None:
                        output[ds["id"]] = ds
    manifests = Path(app.config["INSTANCE_DIR"]) / "datasets"
    if manifests.exists():
        for manifest in sorted(manifests.glob("*/manifest.json")):
            try:
                metadata = json.loads(manifest.read_text())
                family = metadata["family"]
                ds = scan_family(manifest.parent, family, source="Uploaded")
                # ID is independent from the file prefix.
                ds["id"] = manifest.parent.name
                ds["label"] = metadata.get("label", family)
                output[ds["id"]] = ds
            except (OSError, KeyError, ValueError): continue
    return output


def available_gases(ds, channels):
    names = set()
    for ch in channels:
        item = ds["channels"].get(ch, {})
        for gas, desc in item.get("gases", {}).items():
            if desc["data"]: names.add(gas)
    return sorted(names)


def compatible(ds, channels, gases):
    """Return warnings for partial/empty combinations; reject only fully absent pairings."""
    warnings = []
    for ch in channels:
        item = ds["channels"].get(ch)
        if not item: warnings.append(f"Channel {ch} is missing from this dataset."); continue
        if not item["filter"]: warnings.append(f"Missing filter file at {ch} cm⁻¹.")
        present = False
        for gas in gases:
            desc = item["gases"].get(gas)
            if desc and desc["data"]: present = True
            else: warnings.append(f"{gas} at {ch} cm⁻¹: no numerical lookup-table data (or missing file).")
        if not present: warnings.append(f"No usable selected-gas lookup table at {ch} cm⁻¹.")
    return warnings
