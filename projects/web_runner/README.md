# JURASSIC Web Runner

A locally runnable Flask GUI for the upstream [JURASSIC](https://github.com/slcs-jsc/jurassic) scientific radiative-transfer executables. The UI supports light/dark modes, responsive layouts, and interactive Plotly charts. It delegates all scientific calculations to the unmodified JURASSIC C executables.

**Release handoff (7 December 2026):** The updated local prototype supports Nadir/Limb/Zenith geometry controls, built-in or three JuMACS atmospheric climatologies, optional external NetCDF lookup tables, EGA/CGA selection, custom `.tab` profiles, and vertical Jacobian plots. It passed **59 Web Runner tests** and a **three-geometry CLI-vs-Web-Runner numerical comparison with zero observed differences** on the developer laptop. See [VM deployment and verification](docs/VM_HANDOFF.md). The latest local version is **not yet verified on the university VM**.

## Location and safety

Location in this checkout: `projects/web_runner/`. The web runner is an independent Python package. It does **not** change JURASSIC's C sources, example `.ctl` files, or reference results. Runtime files and SQLite data are stored in `projects/web_runner/instance/` (Git-ignored).

## Installation

Python 3.10 or newer with `venv` and `pip` support is required. The installer creates a local `.venv` and installs the package and development dependencies from `pyproject.toml`. It is safe to run again to update the installation. The first install needs access to the configured Python package index.

From the JURASSIC checkout root:

```bash
cd projects/web_runner
./install.sh
./check.sh
./start.sh
```

`./check.sh` runs the Python test suite. `./start.sh` prints the configured address and runs the server in the foreground; press Ctrl+C to stop it. The Plotly JavaScript asset is bundled locally and does not need a CDN. The matplotlib backend is headless (`Agg`).

## Prerequisites for simulations

The web interface can start without the scientific executables, but simulations require a JURASSIC checkout at `JURASSIC_ROOT` (the repository root by default) with compiled `src/climatology`, `src/formod`, and the selected geometry executable (`src/nadir`, `src/limb`, or `src/zenith`). Runs with the kernel option also require `src/kernel`. Build these from the checkout root with `cd src && make -j`. The runner reads the matching `projects/examples/<geometry>/<geometry>.ctl` control file.

The dataset manager discovers bundled lookup tables in `tests/data/` under `JURASSIC_ROOT`, plus compatible datasets uploaded through the interface. A selected channel needs a nonempty `<family>_<channel>.filt` filter and numerical `<family>_<channel>_<gas>.tab` lookup data for at least one selected gas. Partial gas/channel coverage is warned about; provide scientifically valid tables for every selected combination to run a complete simulation. The runner sets `TBLBASE` to that dataset's file prefix; installing the Python package does not generate lookup tables. Without an uploaded atmosphere, the runner uses `src/climatology` to create one.

## User interface

- **Simulation**: Nadir/Limb/Zenith geometry, selectable spectroscopy datasets, gases, channels, radiance or brightness temperature, optional kernels and custom `.tab` atmosphere. **Advanced Mode** exposes geometry-specific controls, built-in/EMAC/GEOSCCM/WACCMX climatologies and grid settings, EGA/CGA, ray stepping and refraction.
- **Configuration**: preview, download generated `.ctl`, import a `.ctl` with an explicit supported-key allowlist. Unknown control directives are ignored, and uploaded file paths are never executed.
- **Dataset Manager**: inspect lookup-table availability and register compatible extra gas/channel data as a ZIP of `.tab`/`.filt` files. This registers existing scientific data; it **does not** create missing spectroscopy.
- **Results**: run status, interactive Plotly and downloadable Matplotlib charts, transmittance, three-panel atmospheric profiles, separate vertical Jacobian line profiles (select quantity/channel/measurement), data table, execution logs and generated configuration.
- **History & Comparison**: browse runs, open historical results, overlay 2–4 runs with matching geometry axes.
- **Downloads**: `rad.tab`, `atm.tab`, `obs.tab`, `config.ctl`, optional `kernel.tab`, publication-quality PNG/SVG, CSV, plots ZIP, full results ZIP.

No user accounts are present as requested. A CSRF session token protects state-changing requests. The app uses a built-in single-worker local queue and a SQLite database. Run statuses are persisted and interrupted jobs are identified after restart. The in-process queue is **development only** and must be replaced with a persistent external worker for reliable multi-process VM deployments.

## Dataset names

For example `boxcar_792.0000_CO2.tab` and `boxcar_792.0000.filt`. A ZIP dataset bundle must contain only flat files matching that pattern with a single family prefix. Each `*.tab` should contain compatible numerical spectral lookup-table data. Header-only tables are identified and warned about. Scientific validity **cannot** be established merely by parsing file names and numeric rows.

All selected channels require a filter and at least one numerical table; partial gas/channel support is shown as a warning. Custom gases require a matching uploaded atmospheric `.tab` file containing all selected gas names in its column headers. In addition, this version limits configured channels/gases (16 each), maximum returned observations (500), worker queue size (6), and execution duration (180 seconds per stage by default).

## Scientific scope

This software delegates **all radiative-transfer calculations** to upstream `climatology`, geometry executables, `formod`, and optional `kernel`. It does not fix or reinterpret JURASSIC model warnings. `make check` regression testing and example reference checks are distinct from successful simulation completion. For the standard Limb/Nadir/Zenith example configurations, a repeatable local validator reported identical arrays in `atm.tab`, `obs.tab` and `rad.tab` against separately executed CLI workflows (zero observed differences, 7 December 2026). This establishes equivalence for those examples, **not independent validation against measurements**. Run `python3 tests/reference_validation.py` after installing the application to reproduce the comparison.

## Project layout

```
src/jurassic_web/
    __init__.py         Flask factory and security headers
    routes.py           UI and API endpoints
    configuration.py    Constrained `.ctl` generation/import
    catalog.py          Lookup-table discovery and dataset registry
    jobs.py             Isolated command runner and status tracking
    storage.py          SQLite run metadata
    parsers.py          ASCII radiance, atmosphere and kernel readers
    plotting.py         Static Matplotlib exports
    templates/          Semantic, accessible HTML
    static/css/         Light/dark neumorphic design tokens and layout
    static/js/          Interactive client logic
    static/vendor/      Bundled Plotly JS
instance/               Runtime files, not committed
    runs/<id>/           Config, inputs, outputs, logs, plots, metadata
    datasets/<id>/       Registered user-supplied spectroscopy packages
tests/                  Unit and HTTP integration tests
```

## Before public VM deployment

This is a feature-rich **local working version**, not a production-hardened public multiuser service. Before making the VM accessible to everyone, add **reverse-proxy HTTPS, network-level or application request rate limits, disk quotas and cleanup, strong OS process isolation (container/unprivileged worker), a persistent queue (RQ/Celery), file antivirus/content scanning as appropriate, observability, and backup policies**. Running scientific executables on uploaded inputs is risky in a public anonymous setting. Do not simply launch the development service on `0.0.0.0` for public access without those controls.

## Configuration and environment

- `JURASSIC_ROOT`: path to upstream checkout (normally derived automatically)
- `JURASSIC_LUT_ROOT`: optional administrator-provided **read-only** NetCDF spectroscopy root; requires `ncdump` (`netcdf-bin` on Ubuntu). Not the JuMACS `data/` directory or an ERA5 meteorology mount.
- `JURASSIC_WEB_INSTANCE`: private state directory (default: `projects/web_runner/instance`)
- `JURASSIC_WEB_HOST`: address to bind (default `127.0.0.1`)
- `JURASSIC_WEB_PORT`: listening port (default `5000`)
- `JURASSIC_WEB_TIMEOUT`: per-stage time limit in seconds (default `180`)
- `JURASSIC_WEB_OMP_THREADS`: OpenMP threads per simulation (default `2`, capped at `8`)

## Known limitations / next phase

- Control import intentionally supports a **subset** of the upstream keys; custom `.ctl` files are not executed verbatim.
- Uploaded spectral tables are checked for basic format and availability, not scientifically validated.
- Atmospheric uploads require JURASSIC-compatible columns; the app does not synthesize new gas profiles.
- In-process jobs do not survive application restart, and concurrent public VM hosting requires an external worker.
- ASCII `rad.tab` parser expects the standard `10 + 2×ND` layout; the initial UI targets example-compatible scenarios.
- Kernels use vertical line profiles (Jacobian on x, altitude on y) with quantity, channel and measurement selectors; kernel output remains downloadable. Review units and legends for additional multi-gas/multi-channel scientific cases.
- The current UI exposes `T0`/`T1`/`DT` numeric time controls rather than Professor Lars's requested single calendar-date picker. Geometry and climatology settings are still grouped under Advanced Mode rather than separate top-level sections.
- Restoring all form selections from historical runs and comparing every plot/export combination remain part of the final usability audit.


### Read-only external NetCDF lookup tables (optional)

The Web Runner can discover administrator-provided NetCDF lookup-table files
without uploading or duplicating the data. For example, on a laptop:

```bash
export JURASSIC_LUT_ROOT=/mnt/slmet_mnt/met_data/lookup_tables
./start.sh
```

Expected layout: `JURASSIC_LUT_ROOT/tria_1cm/nc_1e-3/tria_CCl4.nc`
(and other `tria_<gas>.nc` files). The Web Runner inspects the `tbl_<wavenumber>`
NetCDF metadata using `ncdump -h` (install `netcdf-bin` on Ubuntu), discovers
only channels that occur in a given gas file, and generates `TBLFMT = 3` and
`TBLBASE = .../tria` for an external selection. Legacy ASCII datasets continue
to use `TBLFMT = 1`. The external lookup directory is **read-only to the Web
Runner workflow** and is separate from removable simulation results.

A NetCDF header only establishes that a channel exists; it does not establish
spectroscopic compatibility or that a full JURASSIC simulation will succeed.
Test individual gas/channel combinations locally and review the model logs.
The VM administrator must separately configure an accessible lookup-table path;
the atmospheric-data NFS mount is not automatically a lookup-table source.


### Advanced observation geometry (Nadir, Limb, Zenith)

Use **Advanced Mode → Observation Geometry Parameters** to edit the controls
passed directly to the original JURASSIC geometry executables:

| Geometry | Controls | Defaults |
| --- | --- | --- |
| All | `T0`, `T1`, `DT` (seconds since 2000-01-01T00:00Z) | 0, 0, 1 |
| Nadir | `OBSZ`, `LAT0`, `LAT1`, `DLAT` | 700, −8.01, 8.01, 0.18 |
| Limb | `OBSZ`, `Z0`, `Z1`, `DZ` | 780, 3, 68, 1 |
| Zenith | `OBSZ`, `VPZ`, `THETA0`, `THETA1`, `DTHETA` | 0, 700, −90, 90, 3 |

Altitude values are in km, latitude and zenith angles in degrees. Custom
settings are validated on the server and limited to **500 expected rays** per
run. For limb geometry, `OBSZ` must be above the highest tangent altitude;
for Zenith, `VPZ` must be above `OBSZ`. Values from imported `.ctl` files are
allowlisted and applied to the selected geometry only. Controls are stored
per geometry as you switch between Nadir, Limb and Zenith in the browser.
The original C geometry programs are not modified.

## Advanced atmospheric climatology (JuMACS)

Advanced Mode → **Atmospheric Climatology** supports the original built-in profile
(`CLIM_FILE = -`) and the three upstream JuMACS 1985–2014 monthly-mean NetCDF
products: EMAC, GEOSCCM, and WACCMX. These are stored in the repository's
`data/jumacs_*.nc` files, **not** in the external spectroscopy lookup-table
root `JURASSIC_LUT_ROOT`. The Web Runner only permits these fixed filenames;
previews reject missing/empty files rather than accepting arbitrary paths.

The generated control file passes `CLIM_FILE`, `CLIM_Z0`, `CLIM_Z1`,
`CLIM_DZ`, `CLIM_LAT`, and `CLIM_ZSURF` to the upstream `src/climatology`
executable, which creates `atm.tab`. Geometry's `T0`/`T1`/`DT` also control the
climatology time range. Default altitude grid: 0–90 km, 1-km spacing, latitude
0°, without near-surface refinement. The application limits the grid to at most
250 levels, including surface refinement.

An uploaded custom `.tab` atmosphere is a **separate alternative** to
climatology generation. The browser clears a conflicting input with a notice;
the server also rejects simultaneous custom uploads and JuMACS selections.
For additional gases outside the application's conservative built-in gas
allowlist, a matching custom `.tab` atmosphere is still required: a named
JuMACS product does not guarantee every species is present. Upstream C may
fall back to built-in climatology where a JuMACS variable is absent. Inspect
the **Climatology** log to verify what was actually used.

These models are climatological means, not measured profiles for your
specific observation. Previewing a control file or passing software tests does
not constitute scientific validation of the resulting radiances.

## Advanced radiative-transfer approximation (FORMOD)

**Advanced Mode → Forward Model Approximation** selects the original C
engine's `FORMOD` mode: **EGA** (Emissivity Growth Approximation, `FORMOD = 1`,
JURASSIC default) or **CGA** (Curtis–Godson Approximation, `FORMOD = 0`).
The selected value is included in the generated control file and saved run
parameters. Both modes use the selected lookup tables and existing ray-tracing
controls (`RAYDS`, `RAYDZ`, `REFRAC`), which remain configurable.

`FORMOD = 2` invokes the **external** Reference Forward Model (RFM). It
requires a separate executable and additional settings (e.g. `RFMBIN`,
`RFMTMP`, `RFMHIT`, and `RFMXSC[i]`) and is deliberately **not available**
through this GUI. The backend rejects unsupported `FORMOD` values; imported
control files must also use `0` or `1`. No JURASSIC C code is changed.

For meaningful comparison of EGA and CGA, keep geometry, gases, lookup tables,
channel selection, atmospheric profile, and ray-tracing controls identical
between runs. Matching a numerical sensitivity pattern is not independent
validation of scientific accuracy.
## Reproducible verification and handoff (7 December 2026)

These results were observed on the developer's Ubuntu workstation; they are
**not** a claim that the new branch has already been deployed to or tested on
the university VM.

| Validation | Local result |
| --- | --- |
| `cd projects/web_runner && ./check.sh` | **59 passed** |
| `cd src && make check` | **Passed**, matching upstream reference outputs |
| `python3 projects/web_runner/tests/reference_validation.py` | **PASS** for Limb, Nadir, Zenith |
| CLI vs. Web Runner `atm.tab`, `obs.tab`, `rad.tab` | Same shapes, **max absolute difference 0**, **0 mismatches** for all three geometries |
| EMAC, GEOSCCM, WACCMX JuMACS | Local forward simulations completed |
| `FORMOD = 0` (CGA) | Local simulation completed |
| External HNO4 NetCDF table + custom profile | Local synthetic sensitivity simulations completed; **not** a measured atmospheric validation |

The reference validator runs each original example directly and independently
via an isolated Web Runner application, compares the full numerical tables,
and writes a JSON report. It does not modify existing example files or saved
runs; it requires compiled JURASSIC executables, local `tests/data` lookup
tables and the installed Web Runner Python environment. The reference cases
use the original example configurations: Limb (Boxcar, 5 gases, 792/832
cm⁻¹), Nadir (AIRS, CO2, 667.782/668.541/669.811 cm⁻¹), Zenith (Boxcar,
5 gases, 792/832 cm⁻¹). These checks demonstrate integration equivalence;
they do not test all possible options or establish physical accuracy.

**For the university VM/Docker maintainer:** please read
[docs/VM_HANDOFF.md](docs/VM_HANDOFF.md) **before replacing the live service**.
That document covers the feature-branch checkout, build/install/test commands,
JuMACS and spectroscopy paths, optional NetCDF mounts, safe preview/deployment,
reproducibility checks, the current security caveats and remaining items.
The NFS path `/mnt/slmet_mnt/met_data` mentioned by Amir supplies
meteorological data on the VM; it is **not automatically** a lookup-table
mount and gridded ERA5 data require profile extraction/conversion before they
can be used as `.tab` atmospheric inputs.

### Still open relative to Professor Lars's November 30 feedback

- Replace the exposed `T0`/`T1`/`DT` fields with a single date picker,
  internally converting the selected UTC date to seconds since
  `2000-01-01T00:00:00Z` and setting `T0 = T1`, `DT = 1`.
- Reorganize the form into **Observation Geometry**, **Atmospheric Conditions**,
  **Spectral Configuration**, and **Advanced Settings** sections.
- Complete the edge-case validation, metadata/form-state restoration,
  and scientific labeling audit for the full interactive/static plot gallery.
- Coordinate the container deployment and any NFS/lookup-table mapping with
  Amir; local `/mnt/slmet_mnt/...` paths do not imply a matching VM mount.
