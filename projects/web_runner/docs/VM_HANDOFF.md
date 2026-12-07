# JURASSIC Web Runner — VM / Docker handoff

**Status: 7 December 2026.** This is an implementation and verification guide
for Lars and Amir, **not** a claim that the newest code is deployed. The
existing public endpoint is maintained separately; do not overwrite a live
service without coordinating with its operator.

## 1. Code and scientific dependencies

Use the JURASSIC repository's **`feature/web-runner`** branch. The current
prototype lives under `projects/web_runner/` and invokes the original
compiled C executables. It does not require modifying the scientific C code.
Use a separate *staging checkout/container image* first; do not run branch
switches in a live checkout that contains uncommitted changes.

```bash
git fetch origin
git switch feature/web-runner
git pull --ff-only origin feature/web-runner
make -C src -j2
(cd src && make check)
cd projects/web_runner
./install.sh
./check.sh
```

`./install.sh` needs Python >=3.10, venv and pip access. C compilation needs
the libraries required by upstream JURASSIC (including NetCDF support for
JuMACS). For external lookup-table auto-discovery, install `ncdump` (Ubuntu:
`netcdf-bin`). Ensure `src/climatology`, `src/nadir`, `src/limb`, `src/zenith`,
`src/formod`, and `src/kernel` are executable in the **same container** as
Flask. The checked-in `tests/data/` lookup examples and repository `data/`
JuMACS files must also be present inside that container.

## 2. Dataset paths: do not confuse three different sources

| Source | Location / configuration | Purpose |
| --- | --- | --- |
| Built-in ASCII lookup tables | `$JURASSIC_ROOT/tests/data` | Example AIRS/Boxcar datasets (`TBLFMT=1`) |
| JuMACS EMAC, GEOSCCM, WACCMX | `$JURASSIC_ROOT/data/jumacs_*.nc` | Monthly mean atmospheric profiles; selected via `CLIM_FILE` |
| Optional external NetCDF spectroscopy | `JURASSIC_LUT_ROOT` pointing **inside the container** to a read-only directory | Spectral `tria_<gas>.nc` tables (`TBLFMT=3`) |
| Optional atmospheric `.tab` profile | Uploaded through the web UI | A prepared vertical profile, not a spectral lookup table |

An optional external spectroscopy layout is:

```text
<JURASSIC_LUT_ROOT>/tria_1cm/nc_1e-3/tria_CCl4.nc
<JURASSIC_LUT_ROOT>/tria_1cm/nc_1e-3/tria_HNO4.nc
```

For this example the generated control must use `TBLBASE` ending in
`/tria_1cm/nc_1e-3/tria` and `TBLFMT = 3`. The developer's local test files
under `/mnt/slmet_mnt/met_data/lookup_tables/` are **not committed to Git**
and **not automatically available on the VM**. Map a real, accessible
spectroscopy directory if that feature is needed. The VM's
`/mnt/slmet_mnt/met_data` NFS contains meteorological data per Amir's
December 3 note; **do not assume it contains TRIA lookup tables**. Gridded
ERA5/meteorological products require a separate converter to produce
JURASSIC-compatible vertical `.tab` profiles; that conversion is outside
this release.

## 3. Instance, environment and safe startup

Keep persistent state separate from code, on a private **writable** volume.
`JURASSIC_WEB_INSTANCE` contains `runs.sqlite3`, `runs/` artifacts, and the
Flask session key. Do not copy the developer's laptop instance to the VM;
do not commit this directory or credentials. Ensure the container user has
read access to the code/data and write access to its instance directory.

For an isolated staging check, from `projects/web_runner`:

```bash
export JURASSIC_ROOT="$(cd ../.. && pwd)"
export JURASSIC_WEB_INSTANCE=/path/to/private/persistent/staging-instance
export JURASSIC_WEB_HOST=127.0.0.1
export JURASSIC_WEB_PORT=5000
# Optional, only if mounted inside this container:
# export JURASSIC_LUT_ROOT=/path/to/read-only/lookup_tables
./start.sh
```

`./start.sh` runs Waitress by default, in the foreground. In Docker, supply
those environment variables through the deployment configuration, and bind
the service to a container-reachable address as appropriate for the existing
Nginx reverse proxy. **Do not** expose a development port publicly. Confirm
health, HTTP access, output generation, and reverse-proxy routing in staging
before switching the live service. The existing external URL is
`https://jurassic.jsc.fz-juelich.de/`; the deployment owner should manage
HTTPS, DNS and container rollout. No Kubernetes integration or public VM
upgrade has been performed as part of this local release.

## 4. Reproducibility and acceptance checklist

Run from the **repository root** on a staging checkout with the same code and
test data that will be deployed:

```bash
(cd projects/web_runner && ./check.sh)
(cd src && make check)
python3 projects/web_runner/tests/reference_validation.py
```

The validator automatically chooses the project's `.venv` and independently
runs three cases directly with the C CLI and through an isolated Flask app.
It checks **every numeric row and column** of `atm.tab`, `obs.tab`, and
`rad.tab`, verifies generated-control compatibility, and prints PASS/FAIL.
Its JSON report goes to `$JURASSIC_VALIDATION_REPORT_DIR` if configured,
otherwise the invoking user's home directory. It does not change saved runs
or reference examples. Validation of the three reference cases is distinct
from independent physical validation.

Then use a staging browser to test Nadir/Limb/Zenith input, built-in and the
three JuMACS choices, `FORMOD=1` (EGA) and `FORMOD=0` (CGA), the climatology
log, a kernel plot, downloads and run-history. For JuMACS select **EMAC** and
confirm the climatology log includes `Read JuMACS climatology` and `Write
atmospheric data: atm.tab`. Optional NetCDF TRIA data should only be tested
if correctly provisioned. The local laptop had **59 passing Web Runner
tests**, passed upstream C regression tests, and **zero numerical differences**
for all three CLI-vs-Web-Runner reference cases. Rerun the same checks on the VM;
**local success is not a VM pass**.

## 5. Production caveats and remaining changes

The server currently uses an in-process single-worker queue and SQLite;
queued jobs do not survive restart. This is a local prototype, not a
production-hardened multi-user service. Plan for persistent workers,
resource limits, cleanup/quotas, process isolation, appropriate authentication
or rate limiting, and operational monitoring before broad public access.
Never expose `instance/`, `.env`, secrets or uploaded data in Git.

Professor Lars's remaining UI items: replace `T0/T1/DT` numeric fields with
a **single calendar date**, group atmospheric/geometry/spectral/numerical
settings into their own logical sections, and complete saved-run form-state,
validation, and scientific plot-label audits. These are **not claimed as done**.

Related discussion: https://github.com/slcs-jsc/jurassic/issues/14
