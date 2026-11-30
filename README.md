# Juelich Rapid Spectral Simulation Code

The Juelich Rapid Spectral Simulation Code (JURASSIC) is a fast
infrared radiative transfer model for the analysis of atmospheric
remote sensing measurements.

![logo](https://github.com/slcs-jsc/jurassic/blob/HEAD/docs/logo/JURASSIC_320px.png)

[![release (latest by date)](https://img.shields.io/github/v/release/slcs-jsc/jurassic)](https://github.com/slcs-jsc/jurassic/releases)
[![commits since latest release (by SemVer)](https://img.shields.io/github/commits-since/slcs-jsc/jurassic/latest)](https://github.com/slcs-jsc/jurassic/commits/HEAD)
[![last commit](https://img.shields.io/github/last-commit/slcs-jsc/jurassic.svg)](https://github.com/slcs-jsc/jurassic/commits/HEAD)
[![top language](https://img.shields.io/github/languages/top/slcs-jsc/jurassic.svg)](https://github.com/slcs-jsc/jurassic/tree/HEAD/src)
[![code size](https://img.shields.io/github/languages/code-size/slcs-jsc/jurassic.svg)](https://github.com/slcs-jsc/jurassic/tree/HEAD/src)
[![repo size](https://img.shields.io/github/repo-size/slcs-jsc/jurassic.svg)](https://github.com/slcs-jsc/jurassic/tree/HEAD/src)
[![codacy](https://api.codacy.com/project/badge/Grade/aaba414eaf9e4e6784f13458a285ec2f)](https://app.codacy.com/gh/slcs-jsc/jurassic?utm_source=github.com&utm_medium=referral&utm_content=slcs-jsc/jurassic&utm_campaign=Badge_Grade_Settings)
[![codecov](https://codecov.io/gh/slcs-jsc/jurassic/graph/badge.svg?token=TYGWEJMOLI)](https://codecov.io/gh/slcs-jsc/jurassic)
[![tests](https://img.shields.io/github/actions/workflow/status/slcs-jsc/jurassic/tests.yml?label=tests)](https://github.com/slcs-jsc/jurassic/actions)
[![docs](https://img.shields.io/github/actions/workflow/status/slcs-jsc/jurassic/docs.yml?label=docs)](https://slcs-jsc.github.io/jurassic)
[![status](https://joss.theoj.org/papers/d4705c1b486fe332273aeeb0bfda3dd4/status.svg)](https://joss.theoj.org/papers/d4705c1b486fe332273aeeb0bfda3dd4)
[![license](https://img.shields.io/github/license/slcs-jsc/jurassic.svg)](https://github.com/slcs-jsc/jurassic/blob/HEAD/COPYING)
[![doi](https://zenodo.org/badge/DOI/10.5281/zenodo.4572889.svg)](https://doi.org/10.5281/zenodo.4572889)
[![SWH](https://archive.softwareheritage.org/badge/origin/https://github.com/slcs-jsc/jurassic/)](https://archive.softwareheritage.org/browse/origin/?origin_url=https://github.com/slcs-jsc/jurassic)

## Introduction

The Jülich Rapid Spectral Simulation Code (JURASSIC) is a radiative
transfer model for infrared remote sensing of the Earth's atmosphere. It combines radiative transfer approximations,
spectroscopic lookup tables, and retrieval tools for atmospheric remote
sensing applications.

## Statement of need

Infrared remote sensing observations are widely used to derive atmospheric
temperature, composition, and dynamical variability from satellite, airborne,
balloon-borne, and ground-based measurements. These applications require
radiative transfer calculations that represent the relevant spectroscopy and
viewing geometry while remaining computationally efficient for large
observational data sets, sensitivity studies, and iterative retrievals.

JURASSIC addresses these applications by combining radiative transfer
approximations with precomputed spectroscopic lookup tables. It provides a
research framework for fast mid-infrared forward calculations and
retrievals with configurable atmospheric states, instrument settings, and
observation geometries. The model has been used for temperature and trace gas
retrievals, satellite data analysis, and studies of atmospheric dynamics.

## When should I use JURASSIC?

JURASSIC is intended for applications requiring many repeated infrared
forward model calculations or iterative retrievals for a defined instrument or
spectral configuration. It supports multiple viewing geometries, configurable
instrument settings, finite-difference Jacobians, and optimal estimation
retrievals within the same framework.

For new instrument or channel configurations, suitable lookup tables need to
be generated and the EGA/CGA approximations should be validated against a
line-by-line reference model. Established fast model systems may be preferable
for supported operational sensors, while line-by-line models are appropriate
when greater spectroscopic generality or reference model accuracy is required.

## Features

JURASSIC provides a comprehensive and efficient framework for infrared
radiative transfer simulations, offering key capabilities to support
research, operational, and development workflows:

- **Efficient radiative transfer approximations**: JURASSIC implements
    the Emissivity Growth Approximation (EGA) and the Curtis–Godson
    Approximation (CGA) to model infrared radiative transfer. These
    methods enable rapid yet accurate simulations of atmospheric
    radiances and transmittances across a broad spectral range.

- **Lookup table spectroscopy**: Band
    transmittances are derived from precomputed lookup tables based
    on detailed line-by-line spectroscopy. This approach maintains
    spectroscopic accuracy while largely reducing computational cost,
    making the model suitable for large-scale and near-real-time
    applications.

- **Optimal estimation retrieval framework**: In addition to forward
    modelling, JURASSIC includes an optimal estimation retrieval
    module for inverse modelling of atmospheric state variables. This
    enables the derivation of geophysical parameters such as
    temperature or trace gas volume mixing ratios from observed
    radiances, providing a complete forward–inverse modelling system
    within the same framework.

- **Flexible configuration and modular design**: The model supports
    customizable spectral bands, instrument configurations, and
    atmospheric input fields, allowing users to integrate JURASSIC
    into diverse workflows and existing analysis pipelines.

- **Comparison with reference models**: Published studies and the
    validation material in this repository compare JURASSIC with
    established radiative transfer models, including KOPRA and RFM.

- **Parallel execution for HPC environments**: JURASSIC supports
    parallelism across workflows, OpenMP acceleration across the tool
    suite, and MPI-based task distribution for retrieval workloads.
    This enables efficient execution on multicore CPUs and HPC
    clusters for large datasets and campaign processing.

- **Open source**: JURASSIC is distributed under the GNU General Public
    License (GPL), fostering transparency and collaboration within the
    atmospheric and remote sensing research community.

## Getting started

### Prerequisites

This documentation describes the installation of JURASSIC on a Linux
system. A number of standard tools (gcc, git, make) and software
libraries are needed to install JURASSIC.

Mandatory build and runtime dependencies include:
- GNU Scientific Library (GSL) for numerical calculations
- netCDF-C and HDF5 libraries for file input/output
- GNU C compiler with OpenMP support

A complete list of mandatory and optional dependencies is provided in the
[dependencies file](https://github.com/slcs-jsc/jurassic/blob/HEAD/DEPENDENCIES.md).

### Installation

To install JURASSIC, follow these steps:

**1. Download JURASSIC**

Get the latest or a previous version from the
[JURASSIC releases](https://github.com/slcs-jsc/jurassic/releases) page. After
downloading, extract the release file:

    unzip jurassic-x.y.zip

Alternatively, to get the latest development version, clone the GitHub repository:

    git clone https://github.com/slcs-jsc/jurassic.git

Precompiled Linux x86_64 binaries for development versions are available
from successful runs of the
[binaries workflow](https://github.com/slcs-jsc/jurassic/actions/workflows/binaries.yml).
These working artifacts are intended for testing and expire after 30 days;
see the [installation manual](https://slcs-jsc.github.io/jurassic/installation/)
for download instructions and platform limitations.

**2. Install dependencies**

For the default build, the JURASSIC git repository includes bundled
third-party libraries that can be compiled and installed using a build
script:

    cd [jurassic_directory]/libs
    ./build.sh

This builds the bundled third-party libraries into `libs/build/`.

Alternatively, if you prefer to use existing system libraries, install
the required dependencies manually. Distribution-specific package
information, optional tools, and version details are collected in the
[dependencies file](https://github.com/slcs-jsc/jurassic/blob/HEAD/DEPENDENCIES.md).

**3. Optional: adjust the Makefile for custom setups**

Navigate to the source directory and adjust the `Makefile` as needed:

    cd [jurassic_directory]/src
    edit Makefile

Pay special attention to the following settings:

* Edit the `LIBPATH` and `INCDIR` paths to point to the directories
  where the necessary libraries are located on your system.

* By default, the JURASSIC binaries are linked dynamically. If you
  used the bundled libs, ensure that your runtime environment can find
  the shared libraries in `libs/build/lib`. The example scripts in
  `projects/` set this automatically. If you installed system libraries
  in standard paths, no additional setup is needed. If you prefer
  static linking, you can enable it by setting the `STATIC` flag, which
  allows you to copy and use the binaries on other machines. However,
  in some cases, either static or dynamic linking may not be feasible
  or could cause specific issues.

**4. Compile JURASSIC**

For the default build with bundled libraries, no changes to the `Makefile` are
usually required:

    cd [jurassic_directory]/src
    make [-j]

Run the regression test suite to verify the installation:

    make check

This uses the include and library paths prepared in `libs/build/`.

### Run the examples

JURASSIC includes a `projects` directory containing example setups
that demonstrate different observation geometries and typical model
workflows. This directory can also be used to store your own
experiments.

Running the examples provided in the `projects` directory is a convenient
way to verify that the installation was successful. Example simulations
are provided for three observation geometries. The example scripts set
the runtime library path for the build with bundled libraries automatically and
use `gnuplot` to generate diagnostic plots:

    # Limb
    cd [jurassic_directory]/projects/examples/limb && ./run.sh
    
    # Nadir
    cd [jurassic_directory]/projects/examples/nadir && ./run.sh

    # Zenith
    cd [jurassic_directory]/projects/examples/zenith && ./run.sh

Each example performs a complete radiative transfer simulation. Inside
the corresponding example directory, the scripts generate an observation
geometry file,

    cat obs.tab

a standard mid-latitude atmospheric profile,

    cat atm.tab

and simulated radiances for two or three detector channels:

    cat rad.tab

Kernel functions (Jacobians) are calculated using a finite-difference
method:

    cat kernel.tab

The simulation output is automatically compared with reference data to
verify the correctness of the results. Additionally, `gnuplot` is used
to generate plots of the simulated radiances and kernel functions.

<p align="center">
  <img src="projects/examples/limb/plot_rad.png" alt="limb radiance data" width="30%"/>
  &emsp;
  <img src="projects/examples/nadir/plot_rad.png" alt="nadir radiance data" width="30%"/>
  &emsp;
  <img src="projects/examples/zenith/plot_rad.png" alt="zenith radiance data" width="30%"/>
</p>

<p align="center">
  <img src="projects/examples/limb/plot_kernel_temperature_792.png" alt="limb temperature kernel function" width="30%"/>
  &emsp;
  <img src="projects/examples/nadir/plot_kernel_temperature_668.5410.png" alt="nadir temperature kernel function" width="30%"/>
  &emsp;
  <img src="projects/examples/zenith/plot_kernel_temperature_792.0000.png" alt="zenith temperature kernel function" width="30%"/>
</p>

### Validation and benchmarks

JURASSIC includes reproducible validation and performance studies in the
`projects` directory. Together, these examples cover forward model accuracy,
computational performance, and the complete retrieval workflow.

- [Forward model validation](projects/validation/README.md) compares JURASSIC
  with the RFM line-by-line reference model for limb, nadir, and zenith viewing
  geometries. It evaluates spectral accuracy for representative configurations,
  documents the applicability and limitations of the precomputed lookup tables,
  and provides reference runtime measurements on a single CPU core.

- [CPU/OpenMP benchmarks](projects/benchmark/README.md) evaluate the computational
  performance of the forward model for batched calculations. The benchmarks
  quantify strong scaling with OpenMP across different viewing geometries,
  numbers of spectral channels, gas combinations, and batch sizes, and provide
  reproducible reference results for assessing performance on multicore systems.

- [Retrieval validation and benchmark](projects/retrieval/README.md) provides a
  reproducible synthetic end-to-end limb retrieval for temperature, O3, and HNO3.
  It tests the forward model, finite-difference Jacobians, and optimal estimation
  retrieval together and documents convergence, accuracy, runtime, averaging
  kernels, and formal retrieval uncertainties. The controlled experiment is
  intended as a numerical validation of the retrieval workflow rather than as a
  performance assessment for a specific real instrument.

### Lookup tables

JURASSIC relies on precomputed spectroscopic lookup tables derived
from high-resolution line-by-line calculations. These tables provide
band transmittances used by the radiative transfer approximations
implemented in the model. Precomputed lookup tables for common
configurations are available from the
[JURASSIC data repository](https://datapub.fz-juelich.de/slcs/jurassic/).

Users may either download these datasets or generate custom lookup
tables tailored to specific spectral bands or instrument configurations.
Creating custom lookup tables requires access to a line-by-line
radiative transfer model capable of calculating high-resolution
absorption spectra of a homogeneous gas cell. The lookup tables
distributed with JURASSIC were generated using the
[Reference Forward Model (RFM) from the University of Oxford](https://eodg.atm.ox.ac.uk/RFM/).
Other line-by-line models may be used if they provide the required
absorption spectra for homogeneous gas cells.

## Further information

More detailed information for new users and developers is available in
the [JURASSIC manual](https://slcs-jsc.github.io/jurassic/). The
[GitHub wiki](https://github.com/slcs-jsc/jurassic/wiki) collects links
to manuals, repository files, and related resources.

These are the main references for citing the JURASSIC model in
scientific publications:

* Baumeister, P. F. and Hoffmann, L.: Fast infrared radiative transfer
  calculations using graphics processing units: JURASSIC-GPU v2.0,
  Geosci. Model Dev., 15, 1855–1874,
  <https://doi.org/10.5194/gmd-15-1855-2022>, 2022.

* Hoffmann, L., and M. J. Alexander, Retrieval of stratospheric
  temperatures from Atmospheric Infrared Sounder radiance measurements
  for gravity wave studies, J. Geophys. Res., 114, D07105,
  <https://doi.org/10.1029/2008JD011241>, 2009.

* Hoffmann, L., Kaufmann, M., Spang, R., Müller, R., Remedios, J. J.,
  Moore, D. P., Volk, C. M., von Clarmann, T., and Riese, M.: Envisat
  MIPAS measurements of CFC-11: retrieval, validation, and
  climatology, Atmos. Chem. Phys., 8, 3671-3688,
  <https://doi.org/10.5194/acp-8-3671-2008>, 2008.

* You can cite the source code of JURASSIC by using the DOI
  <https://doi.org/10.5281/zenodo.4572889>. This DOI represents all
  versions, and will always resolve to the latest one. Specific DOIs
  for each release of JURASSIC can be found on the Zenodo website.

Please see the [citation file](https://github.com/slcs-jsc/jurassic/blob/HEAD/CITATION.cff)
for further information.

## Contributing

We are interested in sharing JURASSIC for operational or research
applications. Please do not hesitate to contact us if you have any
further questions or need support. Please see the
[contributing guidelines](https://github.com/slcs-jsc/jurassic/blob/HEAD/CONTRIBUTING.md)
and the
[code of conduct](https://github.com/slcs-jsc/jurassic/blob/HEAD/CODE_OF_CONDUCT.md)
before contributing.

For architecture, builds, testing, and release procedures, see the
[Developer manual](https://slcs-jsc.github.io/jurassic/code-development/).

## License

JURASSIC is distributed under the
[GNU General Public License v3.0](https://github.com/slcs-jsc/jurassic/blob/HEAD/COPYING).

## Contact

Dr. Lars Hoffmann

Jülich Supercomputing Centre, Forschungszentrum Jülich

e-mail: <l.hoffmann@fz-juelich.de>
