#!/usr/bin/env python3
"""One-command read-only end-to-end CLI vs Web Runner numeric validation.

Usage: python3 projects/web_runner/tests/reference_validation.py

All scientific execution takes place in isolated temporary directories.
Repository source, examples, datasets, and existing Web Runner instance
are never written to. A JSON report is written in your home directory (or JURASSIC_VALIDATION_REPORT_DIR).
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path


CASES = {
    "limb": {
        "dataset": "boxcar",
        "gases": ["CO2", "H2O", "O3", "F11", "CCl4"],
        "channels": ["792.0000", "832.0000"],
        "output": "radiance",
    },
    "nadir": {
        "dataset": "airs",
        "gases": ["CO2"],
        "channels": ["667.7820", "668.5410", "669.8110"],
        "output": "bbt",
    },
    "zenith": {
        "dataset": "boxcar",
        "gases": ["CO2", "H2O", "O3", "F11", "CCl4"],
        "channels": ["792.0000", "832.0000"],
        "output": "bbt",
    },
}

# ASCII files are rounded by the original C writer; this tests all rows,
# columns, and channels with small conservative numerical tolerances.
RTOL = 2e-6
ATOL = 1e-10
TIMEOUT = 180


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def log(message):
    print(message, flush=True)


def run_command(args, cwd, timeout=TIMEOUT, env=None):
    result = subprocess.run(args, cwd=cwd, env=env, text=True, errors="replace",
                            capture_output=True, timeout=timeout, check=False)
    if result.returncode:
        raise RuntimeError(
            f"Command failed (exit {result.returncode}): {' '.join(map(str, args))}\n"
            + (result.stdout + result.stderr)[-5000:]
        )
    return result.stdout + result.stderr


def selected_ctl_values(text):
    found = {}
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("#") or not line:
            continue
        match = re.fullmatch(r"([A-Za-z][A-Za-z0-9_]*(?:\[\d+\])?)\s*=\s*(\S+)", line)
        if match:
            key, value = match.groups()
            require(key not in found, f"Duplicate control directive: {key}")
            found[key] = value
    return found


def verify_reference(reference_text, spec, geometry):
    values = selected_ctl_values(reference_text)
    require(int(values["NG"]) == len(spec["gases"]), f"{geometry}: reference NG differs")
    require(int(values["ND"]) == len(spec["channels"]), f"{geometry}: reference ND differs")
    for index, gas in enumerate(spec["gases"]):
        require(values.get(f"EMITTER[{index}]") == gas, f"{geometry}: reference gas {index} differs")
    for index, ch in enumerate(spec["channels"]):
        require(values.get(f"NU[{index}]") == ch, f"{geometry}: reference channel {index} differs")
    expected_bbt = "1" if spec["output"] == "bbt" else "0"
    require(values.get("WRITE_BBT", "0") == expected_bbt,
            f"{geometry}: reference WRITE_BBT differs")
    require(values.get("TBLFMT", "1") == "1", f"{geometry}: expected ASCII lookup tables")
    return values


def prepare_direct_ctl(root, geometry, spec, directory):
    reference_file = root / "projects" / "examples" / geometry / (geometry + ".ctl")
    original = reference_file.read_text()
    values = verify_reference(original, spec, geometry)
    prefix = (reference_file.parent / values["TBLBASE"]).resolve()
    expected = (root / "tests" / "data" / spec["dataset"]).resolve()
    require(prefix == expected,
            f"{geometry}: reference lookup prefix {prefix} != expected {expected}")
    require(bool(list(prefix.parent.glob(prefix.name + "_*"))),
            f"{geometry}: missing reference lookup-table files for {prefix}")
    replacement = re.sub(r"(?m)^\s*TBLBASE\s*=\s*\S+\s*$",
                         "TBLBASE = " + str(expected), original)
    require(replacement != original, f"{geometry}: could not normalize TBLBASE")
    (directory / "reference.ctl").write_text(replacement)
    return values, reference_file


def load_numeric(path):
    import numpy as np
    require(path.is_file() and path.stat().st_size > 0, f"Missing or empty: {path.name}")
    arr = np.loadtxt(path, comments="#", ndmin=2)
    require(arr.ndim == 2 and arr.size > 0 and np.isfinite(arr).all(),
            f"Non-finite or empty data in {path.name}")
    return arr


def compare_numeric(expected_file, actual_file, stage, n_channels):
    import numpy as np
    expected = load_numeric(expected_file)
    actual = load_numeric(actual_file)
    require(expected.shape == actual.shape,
            f"{stage}: shape mismatch: CLI {expected.shape} vs Web Runner {actual.shape}")
    if stage == "rad.tab":
        require(actual.shape[1] == 10 + 2 * n_channels,
                f"rad.tab: expected {10 + 2 * n_channels} columns, got {actual.shape[1]}")
        require(np.any(np.abs(expected[:, 10:10+n_channels]) > 1e-12),
                "CLI radiances/brightness temperatures are unexpectedly all zero")
    delta = np.abs(actual - expected)
    close = np.isclose(expected, actual, rtol=RTOL, atol=ATOL, equal_nan=False)
    mismatches = np.argwhere(~close)
    status = {
        "status": "PASS" if len(mismatches) == 0 else "FAIL",
        "rows": int(expected.shape[0]), "columns": int(expected.shape[1]),
        "max_abs_difference": float(np.max(delta)),
        "mismatching_cells": int(len(mismatches)),
        "rtol": RTOL, "atol": ATOL,
    }
    if len(mismatches):
        status["first_mismatches"] = [
            {"row": int(i), "column": int(j), "cli": float(expected[i, j]),
             "web": float(actual[i, j])}
            for i, j in mismatches[:6]
        ]
    return status


def verify_generated_control(reference_ctl, generated_ctl, spec, geometry):
    # The generated control adds defaults absent from the sample. Confirm
    # every explicit scientific option in the original sample was preserved.
    skip = {"TBLBASE"}
    for key, value in reference_ctl.items():
        if key in skip:
            continue
        require(key in generated_ctl,
                f"{geometry}: Web Runner control is missing reference setting {key}")
        if key.startswith("NU["):
            same = math.isclose(float(value), float(generated_ctl[key]), abs_tol=0.00005)
        else:
            same = value == generated_ctl[key]
        require(same,
                f"{geometry}: {key} mismatch ({value} vs {generated_ctl[key]})")
    expected = {
        "FORMOD": "1", "TBLFMT": "1", "REFRAC": "1", "WRITE_BBT": "1" if spec["output"] == "bbt" else "0",
        "CLIM_FILE": "-", "RAYDS": "10", "RAYDZ": "0.1",
    }
    for k, v in expected.items():
        require(generated_ctl.get(k) == v,
                f"{geometry}: {k} expected {v}, got {generated_ctl.get(k)}")


def cli_baseline(root, geometry, directory, env):
    result = {}
    for step, argv in (
        ("climatology", [root / "src" / "climatology", "reference.ctl", "atm.tab"]),
        ("geometry", [root / "src" / geometry, "reference.ctl", "obs.tab"]),
        ("formod", [root / "src" / "formod", "reference.ctl", "obs.tab", "atm.tab", "rad.tab"]),
    ):
        output = run_command([str(x) for x in argv], cwd=directory, env=env)
        (directory / (step + ".log")).write_text(output)
        result[step] = {"status": "PASS", "log_last_lines": output.splitlines()[-4:]}
    return result


def web_run(app, geometry, spec, root, parent):
    from jurassic_web.configuration import GEOMETRY_DEFAULTS
    from jurassic_web.catalog import datasets
    import time as clock
    catalogue = datasets(app)
    require(spec["dataset"] in catalogue,
            f"Web Runner catalogue has no '{spec['dataset']}' dataset")
    payload = {
        "geometry": geometry, "dataset": spec["dataset"],
        "gases": list(spec["gases"]), "channels": list(spec["channels"]),
        "output": spec["output"], "formod": 1,
        "rayds": 10, "raydz": 0.1, "refrac": True, "kernel": False,
        "climatology": "built_in", "geometry_params": GEOMETRY_DEFAULTS[geometry],
    }
    client = app.test_client()
    response = client.get("/")
    require(response.status_code == 200, "Web Runner index failed to load")
    with client.session_transaction() as session:
        csrf_token = session["csrf"]
    headers = {"X-CSRF-Token": csrf_token}
    preview = client.post("/api/config/preview", json=payload, headers=headers)
    require(preview.status_code == 200,
            f"Web Runner preview failed: HTTP {preview.status_code}: {preview.get_json()}")
    run = client.post("/api/runs", json=payload, headers=headers)
    require(run.status_code == 202,
            f"Web Runner run API rejected example: HTTP {run.status_code}: {run.get_json()}")
    uid = run.get_json()["id"]
    deadline = clock.monotonic() + (3 * TIMEOUT + 60)
    while True:
        record = client.get("/api/runs/" + uid).get_json()
        require(record, f"Web Runner run {uid} not found")
        if record["status"] in ("completed", "failed", "interrupted"):
            break
        if clock.monotonic() >= deadline:
            raise RuntimeError(f"Web Runner {geometry} run timed out (id {uid})")
        clock.sleep(0.25)
    run_dir = Path(app.config["INSTANCE_DIR"]) / "runs" / uid
    require(record["status"] == "completed",
            f"Web Runner {geometry} run {uid} ended as {record['status']}: {record.get('error', '')}. "
            + (run_dir / "logs" / "web_runner.log").read_text(errors="replace")[-3000:]
            if (run_dir / "logs" / "web_runner.log").exists() else
            f"Web Runner {geometry} run {uid} ended as {record['status']}: {record.get('error', '')}")
    return uid, run_dir, preview.get_json()["text"]


def main():
    root = Path(os.environ.get("JURASSIC_ROOT", str(Path(__file__).resolve().parents[3]))).expanduser().resolve()
    web = root / "projects" / "web_runner"
    venv_python = web / ".venv" / "bin" / "python"
    require(web.is_dir(), f"Web Runner not found at {web}")
    require(venv_python.is_file(), f"Web Runner Python virtualenv missing: {venv_python}")
    if Path(sys.prefix).resolve() != (web / ".venv").resolve():
        log("Using Web Runner's existing Python environment ...")
        os.execv(str(venv_python), [str(venv_python), os.path.abspath(sys.argv[0]), *sys.argv[1:]])
    revision = run_command(["git", "-C", str(root), "rev-parse", "--short", "HEAD"], cwd=root).strip()
    branch = run_command(["git", "-C", str(root), "branch", "--show-current"], cwd=root).strip()
    require(branch == "feature/web-runner",
            f"Refusing to run on branch '{branch}', expected feature/web-runner")
    for executable in ("climatology", "nadir", "limb", "zenith", "formod"):
        path = root / "src" / executable
        require(path.is_file() and os.access(path, os.X_OK),
                f"Missing compiled JURASSIC executable: {path}")
    sys.path.insert(0, str(web / "src"))
    sys.dont_write_bytecode = True
    from jurassic_web import create_app
    import numpy as np  # noqa: F401; verify dependency

    timestamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    report_dir = Path(os.environ.get("JURASSIC_VALIDATION_REPORT_DIR", str(Path.home()))).expanduser().resolve()
    report_dir.mkdir(parents=True, exist_ok=True)
    report_file = report_dir / f"jurassic_reference_validation_{timestamp}.json"
    report = {"revision": revision, "branch": branch, "relative_tolerance": RTOL,
              "absolute_tolerance": ATOL, "cases": {}, "status": "RUNNING",
              "note": "Independent CLI vs isolated Web Runner execution; not independent physics validation."}
    log("JURASSIC numerical reference validation")
    log(f"Repository: {root} | branch: {branch} | revision: {revision}")
    log("Scientific examples and saved Web Runner runs will not be modified.")
    try:
        log("\n[1/2] Running Web Runner regression tests ...")
        completed = subprocess.run([str(venv_python), "-m", "pytest", "-q", "-p", "no:cacheprovider", "tests"],
                                   cwd=web, text=True, capture_output=True,
                                   timeout=180, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
        log((completed.stdout + completed.stderr).strip()[-2500:])
        require(completed.returncode == 0, "Web Runner regression tests failed")
        report["web_runner_tests"] = "PASS"
        log("\n[2/2] Comparing all three scientific reference geometries ...")
        with tempfile.TemporaryDirectory(prefix="jurassic-web-science-check-") as temporary:
            work = Path(temporary)
            app = create_app({"JURASSIC_ROOT": root, "INSTANCE_DIR": work / "web_instance",
                              "JURASSIC_LUT_ROOT": "", "RUN_TIMEOUT": TIMEOUT,
                              "OMP_THREADS": 1, "MAX_ACTIVE_RUNS": 1, "TESTING": True})
            env = {**os.environ, "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
            try:
                for geometry, spec in CASES.items():
                    log(f"\n--- {geometry.upper()} | {spec['dataset']} | "+
                        ",".join(spec["gases"]) + " ---")
                    case = {"status": "RUNNING", "gases": spec["gases"],
                            "channels": spec["channels"], "output": spec["output"], "comparisons": {}}
                    report["cases"][geometry] = case
                    try:
                        reference_dir = work / (geometry + "_cli")
                        reference_dir.mkdir()
                        reference_ctl, reference_file = prepare_direct_ctl(root, geometry, spec, reference_dir)
                        case["example_control_sha256"] = hashlib.sha256(reference_file.read_bytes()).hexdigest()
                        case["cli_stages"] = cli_baseline(root, geometry, reference_dir, env)
                        uid, run_dir, generated = web_run(app, geometry, spec, root, work)
                        case["web_run_id_isolated"] = uid
                        generated_ctl = selected_ctl_values(generated)
                        verify_generated_control(reference_ctl, generated_ctl, spec, geometry)
                        # Isolated Web Runner writes exactly this previewed file.
                        require((run_dir / "config.ctl").read_text() == generated,
                                "Preview and executed Web Runner control files differ")
                        for name in ("atm.tab", "obs.tab", "rad.tab"):
                            comparison = compare_numeric(reference_dir / name, run_dir / name,
                                                         name, len(spec["channels"]))
                            case["comparisons"][name] = comparison
                            log(f" {name:<9} {comparison['status']:<4} "
                                f"shape={comparison['rows']}x{comparison['columns']} "
                                f"max |Δ|={comparison['max_abs_difference']:.3g} "
                                f"mismatches={comparison['mismatching_cells']}")
                            require(comparison["status"] == "PASS",
                                    f"{geometry} {name} has numeric mismatches: "
                                    + json.dumps(comparison.get("first_mismatches", [])))
                        case["status"] = "PASS"
                    except Exception as exc:
                        case["status"] = "FAIL"
                        case["error"] = str(exc)
                        log(f" FAIL: {str(exc)[-900:]}")
                # Wait until all run threads exit before deleting their temporary files.
            finally:
                app.extensions["jurassic_queue"].pool.shutdown(wait=True)
        report["status"] = "PASS" if all(v["status"] == "PASS" for v in report["cases"].values()) and len(report["cases"]) == 3 else "FAIL"
    except Exception as exc:
        report["status"] = "FAIL"
        report["error"] = str(exc)
        report["traceback_tail"] = traceback.format_exc()[-2500:]
        log("\nERROR: " + str(exc)[-1500:])
    finally:
        report_file.write_text(json.dumps(report, indent=2) + "\n")
        log(f"\nRESULT: {report['status']}")
        log(f"Report: {report_file}")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print("VALIDATION COULD NOT START: " + str(exc), file=sys.stderr, flush=True)
        sys.exit(1)
