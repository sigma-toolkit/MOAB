# MOAB: Mesh-Oriented datABase

MOAB is a software component for representing for creating, storing and accessing mesh data. MOAB can describe structured and unstructured mesh, consisting of elements in the finite element "zoo". The functional interface to MOAB is simple yet powerful, allowing the representation of many types of metadata commonly found on the mesh. MOAB is optimized for efficiency in space and time, based on access to mesh in chunks rather than through individual entities, while also versatile enough to support individual entity access. MOAB can be used in several ways:

A few highlights of the capabilities in MOAB include:

- Representation of 0-3d elements in the finite element "zoo" (including support for quadratic elements), as well as support for polygon and polyhedron entities
- Highly efficient storage and query of structured and unstructured mesh (e.g. a brick-shaped hex mesh requires approximately 25 and 55 MB per million hex elements in the structured and unstructured representations, respectively)
- Powerful data model allowing representation of various metadata in the form of "sets" (arbitrary groupings of mesh entities and sets) and "tags" (annotation of entities, sets, and entire mesh)
- Open source (LGPL) mesh readers/writers for Sandia ExodusII, CUBIT .cub save/restore, VTK, GMsh, and other mesh formats with capability to translate between them uniformly
- Flexible access to MOAB routines from C and Fortran through _iMesh_ and _iMOAB_ interfaces are available
- A high level Python interface (_PyMOAB_) based on Cython bindings can also be enabled

Several computational solvers in various scientific domains such as nuclear engineering, climate modeling, nonlinear thermo-mechanics, CFD, etc have been built on top of MOAB. Other common use-cases where MOAB is often applied are:

- Unstructured mesh generation and manipulation for complex geometry
- Mesh quality computation along with algorithms for smoothing and optimization
- Solution field transfers for multi-physics problems
  - High-order interpolation between unstructured grids in two and three dimensions
  - Conservative remappng between meshes on the sphere for Climate problems

MOAB was developed originally as part of the CUBIT project at Sandia National Laboratories, and has been partially funded by the DOE SciDAC program (TSTT, ITAPS, FASTMath), ASCR (CESAR), and DOE-NE (NEAMS program). More recently, DOE-BER programs under the E3SM project have provided support for enabling scalable solution transfer techniques for climate applications.

MOAB is distributed under an open-source, GNU LGPL licensing agreement. [![LGPL-version3 License](https://img.shields.io/badge/license-LGPLv3-green)](LICENSE)

## Repository Location

MOAB development happens on GitHub at [sigma-toolkit/MOAB](https://github.com/sigma-toolkit/MOAB), with `main` as the default branch. The former Bitbucket repository (`fathomteam/moab`) is archived and read-only as of MOAB 5.7.0; please open all issues and pull requests on GitHub. [MIGRATION.md](MIGRATION.md) explains how the Bitbucket history, issues and pull requests were carried over.

To point an existing Bitbucket clone at the new location:

```bash
# Update repo location
git remote set-url origin https://github.com/sigma-toolkit/MOAB.git
# Rename master to main
git branch -m master main
git fetch origin
git branch -u origin/main main
git remote set-head origin -a
```

## Continuous Integration

Every push to `main` and every pull request is built and tested with [GitHub Actions](https://github.com/sigma-toolkit/MOAB/actions/workflows/ci.yml). The workflow in [.github/workflows/ci.yml](.github/workflows/ci.yml) concentrates on the CMake build system:

| Job | Build system | What it covers |
|---|---|---|
| `cmake-serial` | CMake | Serial builds: GCC Debug and Clang Release without HDF5, NetCDF or TempestRemap, and Clang Debug with Eigen3 and TempestRemap; unit tests; downstream consumer check |
| `cmake-mpi` | CMake | MPI build with HDF5, NetCDF, PnetCDF, Zoltan, Metis, Eigen3 and TempestRemap; full test suite, including the mbtempest regression matrix |
| `cmake-pymoab` | CMake | MPI build with PyMOAB, the `pip install .` workflow and the Python tests |
| `coverage` | CMake | C++ coverage of the core library, uploaded to Codecov (`cmake-pymoab` uploads the Python coverage) |
| `autotools-bootstrap` | Autotools (deprecated) | The one remaining Autotools build: installs MOAB with `install-bootstrap.sh --autotools --download-all`, which builds every dependency from source and enables Eigen3 and TempestRemap |

In addition, Buildbot runs scheduled builds of `main` and `develop` on a wider set of compilers and configurations. Results that are submitted to CDash can be browsed on the [MOAB CDash dashboard](https://my.cdash.org/index.php?project=MOAB).

[![CDash Dashboard](https://img.shields.io/badge/CDash-dashboard-blue)](https://my.cdash.org/index.php?project=MOAB)
[![GitHub Actions CI Status](https://github.com/sigma-toolkit/MOAB/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/sigma-toolkit/MOAB/actions/workflows/ci.yml)
[![CircleCI Status](https://circleci.com/bb/fathomteam/moab/tree/master.svg?style=shield)](https://circleci.com/bb/fathomteam/moab)
[![Coverity Scan Build Status](https://scan.coverity.com/projects/6201/badge.svg)](https://scan.coverity.com/projects/moab)
[![codecov](https://codecov.io/gh/sigma-toolkit/MOAB/graph/badge.svg?token=0UV2156Q4Y)](https://codecov.io/gh/sigma-toolkit/MOAB)
[![Codacy Badge](https://app.codacy.com/project/badge/Grade/e9bfd1c9ed064dfbb5a64a7e6bfdccca)](https://app.codacy.com/gh/sigma-toolkit/MOAB/dashboard?utm_source=gh&utm_medium=referral&utm_content=&utm_campaign=Badge_grade)

### Dashboard submissions (CDash)

MOAB publishes test results to the public CDash instance at
[my.cdash.org/index.php?project=MOAB](https://my.cdash.org/index.php?project=MOAB).
Once you have a CMake build directory configured with `-DENABLE_TESTING=ON`,
you can submit a dashboard from any developer machine.

**One-shot submission** (configure / build / test / submit):

```bash
ctest -D Experimental -j8       # ad-hoc submission, lands in "Experimental"
ctest -D Nightly      -j8       # for scheduled overnight runs
ctest -D Continuous   -j8       # for CI loops
```

**Granular workflow** (useful when you want to keep going past test failures):

```bash
ctest -D ExperimentalStart
ctest -D ExperimentalConfigure
ctest -D ExperimentalBuild  -j8
ctest -D ExperimentalTest   -j8 || true   # do not bail on red tests
ctest -D ExperimentalSubmit
```

#### Site and build-name conventions

Each submission is identified by two fields visible on CDash:

- **`CTEST_SITE`** — the physical machine. Auto-derived from `hostname`
  (stripping any trailing `.local`).
- **`CTEST_BUILD_NAME`** — the build configuration. Auto-derived from the
  resolved feature flags using the scheme
  `<os>-<arch>-<compiler><major>-<buildtype>[+tag1+tag2...]`,
  e.g. `macOS-arm64-appleclang17-Rel+mpi+h5+nc+pnc+eig+zlt+tr+bla+f`.

The auto-derivation lives in `config/CTestBuildName.cmake`. Toggling any
`ENABLE_*` option (HDF5, MPI, TempestRemap, Zoltan, …) automatically changes
the build-name suffix, so different feature combinations show up as
distinct rows on CDash without any per-host editing.

To extend the suffix with a new feature, add a `"ENABLE_FOO;short"` pair to
`_moab_feature_map` in `config/CTestBuildName.cmake`. Do not reorder
existing entries: the fixed order is what makes re-runs of the same
configuration collapse to a single dashboard row.

#### Per-machine overrides

Either field can be overridden from the environment or from the CMake
command line if you need a non-default identity for one configuration
(e.g. a parallel GCC trial alongside the normal Clang build):

```bash
CTEST_SITE="mac-alt" \
CTEST_BUILD_NAME="macOS-arm64-gcc14-Rel+mpi+h5+experiment-fpe" \
  ctest -D Experimental
```

#### CDash configuration files

- `CTestConfig.cmake` (repo root) — defines the CDash drop target
  (`my.cdash.org`, project `MOAB`) and the nightly start time.
- `config/CTestBuildName.cmake` — derives `CTEST_SITE` / `CTEST_BUILD_NAME`
  and the feature-tag suffix.
- `CMakeLists.txt` — calls `include(CTest)` (inside the `ENABLE_TESTING`
  block) which generates `DartConfiguration.tcl` in the build directory.

For auth-protected submissions (when MOAB's CDash project requires it),
export a token before submitting:

```bash
export CTEST_TOKEN="<paste-token-from-cdash-profile>"
ctest -D Experimental
```

## Documentation

Detailed API documentation and user/development guides are available for the following repository branches, updated daily.

- [main](https://web.cels.anl.gov/projects/sigma/docs/moab/index.html)
- [develop](https://web.cels.anl.gov/projects/sigma/docs/moab-develop/index.html)

### Building Documentation Locally

To build the API documentation locally using Doxygen:

```bash
mkdir build
cd build
cmake .. -DBUILD_DOCUMENTATION=ON
make docs
```

The documentation will be generated in `build/html/` and can be viewed by opening `build/html/index.html` in your web browser. See `doc/README` for more detailed instructions.

## MOAB Pre-installed

- MOAB pre-installed docker image: [![Docker for MOAB](https://img.shields.io/docker/pulls/vijaysm/moab-root?style=flat-square)](https://hub.docker.com/repository/docker/vijaysm/moab-root)
- MOAB tools with anaconda: [![conda-forge MOAB](https://img.shields.io/conda/pn/conda-forge/moab?color=blue&label=conda&style=plastic)](https://anaconda.org/conda-forge/moab)

## Optional Dependencies

- **MPI**: MOAB supports usage of MPICH and OpenMPI libraries configured externally in order to enable scalable mesh manipulation algorithms.
- **HDF5**: In order to manage the data dependencies and to natively support parallel I/O, MOAB uses a custom file format that can represent the entire MOAB data model in a native HDF5-based file format. Support for this file format requires version 5 of the HDF library, which can be obtained at [HDF5].
- **NetCDF**: MOAB library optionally depends on the NetCDF libraries (C and C++) to compile the ExodusII reader/writer. To get netcdf, go to [NetCDF].
- **Metis**/**ParMetis**: MOAB can use the Metis or ParMetis library for partitioning mesh files in serial and parallel respectively
- **Zoltan**: Support for online partitioning through Zoltan (and its dependencies on Scotch, ParMetis etc) can be utilized through the partitioner tool
- **TempestRemap**: Provide support for both offline and online remapping of Climate field data on unstructured spherical meshes
- **Eigen3**: A substitute for BLAS/LAPACK interfaces. However if _TempestRemap_ tools are to be built, this becomes a required dependency

## Quick Install: MOAB with All Its Dependencies

The fastest way to a working MOAB is `install/install-moab.sh`. It builds MOAB
together with its third-party libraries (TPLs), using any you already have and
downloading and building the rest. Alternatively, install MOAB with [Spack](#with-spack).

### 1. See what will happen on this machine

```bash
./suggest_configuration.sh
```

It detects the machine (known HPC systems get their recommended modules),
the compilers and MPI, and which TPLs it finds in your environment. It checks
that the toolchain compiles and links, and prints a validated plan with
ready-to-run commands: `install-moab.sh`, the plain `configure` and `cmake`
commands, a Spack spec, and on E3SM machines the E3SM-profile command. It
accepts the same options as `install-moab.sh`. See `./suggest_configuration.sh --help`.

### 2. Build and install

```bash
# MOAB + every TPL built from source (HDF5, NetCDF-C, PnetCDF, METIS,
# ParMETIS, Zoltan, Eigen3, TempestRemap); only needs compilers + MPI
./install/install-moab.sh --download-all --prefix=$HOME/install/moab

# Default: HDF5 (MOAB's native I/O), METIS and Eigen3 built from source;
# every other TPL is optional
./install/install-moab.sh --prefix=$HOME/install/moab

# Add the E3SM stack (PnetCDF, Zoltan, TempestRemap) to that
./install/install-moab.sh --with-e3sm-tpls

# Use libraries you already have; build whatever is missing
HDF5_DIR=/opt/hdf5 NETCDF_DIR=/opt/netcdf ./install/install-moab.sh --download-metis

# MOAB is built with CMake by default; the deprecated autotools build is
# still available for this release (same TPLs)
./install/install-moab.sh --autotools --download-all

# Serial (no MPI) build
./install/install-moab.sh --serial-build --download-hdf5 --download-netcdf

# On an E3SM machine, take modules and paths from E3SM's machine files
./install/install-moab.sh --profile=e3sm --machine=perlmutter --compiler=gnu --yes
```

Without a MOAB checkout, the bootstrap fetches the script and clones MOAB:

```bash
curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh \
    | bash -s -- --download-all --prefix=$HOME/install/moab
```

For every TPL you can pass `--<tpl>-root=PATH`, `--download-<tpl>` or
`--without-<tpl>`. The TPLs are `eigen`, `hdf5`, `netcdf`, `pnetcdf`, `metis`,
`parmetis`, `zoltan` and `tempestremap`. You can also set `<TPL>_PATH`,
`<TPL>_DIR` or `<TPL>_ROOT` in the environment; `*_PATH` overrides `*_DIR`
overrides `*_ROOT`. Re-running the script resumes where it stopped and
rebuilds only what changed. Preview a run with `--dry-run --verbose`.
[install/INSTALL-MOAB.md](install/INSTALL-MOAB.md) documents every option.

### With Spack

MOAB is in Spack's builtin repository. Install it with all TPLs:

```bash
spack install moab@master +mpi +hdf5 +netcdf +pnetcdf +zoltan +eigen +metis +parmetis +tempest
```

`+tempest` (TempestRemap) requires `+hdf5 +netcdf`; `+shared`, `+debug` and
`+fortran` are also available. To get the spec that matches what
`install-moab.sh` would build here (compiler, MPI provider, TPL choices), run:

```bash
./install/install-moab.sh --print-spack-spec --download-all | grep -v '^#'
```

## Configuration and Build from Source

- MOAB requires a C++14-capable compiler. CMake (version 3.20 or newer) is the recommended and primary build system and supports all platforms (including Windows). Both workflows below follow the same pattern of commands to build and install on your platform.
- **Deprecation notice**: the Autotools workflow is deprecated as of MOAB 5.7.0 and will be removed in the next release. Please migrate any Autotools-based build scripts to CMake.

### **Autotools based configuration workflow (deprecated)**

- Please ensure that the autotools toolchain is pre-installed locally. We recommend a minimum autoconf version of _v2.69_.
- Run `autoreconf -fi` to generate the configure script
- Run the `configure --help` script in the top source directory to see a list of available configure options.
  - Use `--prefix=INSTALL_DIR` to specify installation directory
  - Override default compilers with environment or user options: `CC, CXX, FC, F77`
  - If you have **MPI** installed, use `--with-mpi=$MPI_DIR`
  - If you have **HDF5** and **NetCDF** installed, use `--with-hdf5=$HDF5_DIR` and `--with-netcdf=$NETCDF_DIR` to specify external dependencies.
  - Similarly for **Metis** or **ParMetis** dependencies, use `--with-metis=$METIS_DIR` and `--with-parmetis=$PARMETIS_DIR` respectively
  - If you have **Zoltan** installed, use `--with-zoltan=$ZOLTAN_DIR`
  - **Auto-Download options**: MOAB now supports automatic dependency download and configuration that has been tested on various platforms and architectures.
    - _HDF5_: Use `--download-hdf5` OR `--download-hdf5=TARBALL_PATH`
    - _NetCDF_: Use `--download-netcdf` OR `--download-netcdf=TARBALL_PATH`
    - _Metis_: Use `--download-metis` OR `--download-metis=TARBALL_PATH`
    - _TempestRemap_: Use `--download-tempestremap` OR `--download-tempestremap=master` (to build from Git master)
- Now run the `configure` script with desired configuration options either in-source or out-of-source (build) directory.

### **CMake based configuration workflow**

- Please ensure you have CMake (>= 3.20) available locally.
- Run `ccmake` visual configuration editor or `cmake` to get a bare configuration of MOAB
- If you would like to override the compiler used by default, use the following variables to override
  - C: `-DCMAKE_C_COMPILER=mpicc`
  - C++: `-DCMAKE_CXX_COMPILER=mpicxx`
  - Fortran: `-DCMAKE_Fortran_COMPILER=mpif90`
- Specify your installation directory by using `-DCMAKE_INSTALL_PREFIX=$MOAB_INSTALL_PATH`
- If you have **MPI** installed, use `-DENABLE_MPI=ON -DMPI_HOME=$MPI_DIR`
- If you have **HDF5** installed, use `-DENABLE_HDF5=ON -DHDF5_ROOT=$HDF5_DIR`
- If you have **NetCDF** installed, use `-DENABLE_NETCDF=ON -DNETCDF_DIR=$NETCDF_DIR`.
- If you have **PnetCDF** installed, use `-DENABLE_PNETCDF=ON -DPNETCDF_DIR=$PNETCDF_DIR` (NetCDF is optional: a PnetCDF-only build still reads and writes climate NetCDF files and works with TempestRemap, but has no Exodus support)
- For **Eigen3**, use `-DENABLE_EIGEN=ON -DEigen3_DIR=$EIGEN_PREFIX/share/eigen3/cmake` (the directory containing `Eigen3Config.cmake`)
- For **TempestRemap** (requires Eigen3), use `-DENABLE_TEMPESTREMAP=ON -DTEMPESTREMAP_DIR=$TEMPESTREMAP_DIR`
- Similarly for **Metis** or **ParMetis** dependencies, use `-DENABLE_METIS=ON -DMETIS_DIR=$METIS_DIR` and `-DENABLE_PARMETIS=ON -DPARMETIS_DIR=$PARMETIS_DIR` respectively
- If you have **Zoltan** installed, use `-DENABLE_ZOLTAN=ON -DZOLTAN_DIR=$ZOLTAN_DIR` options

- Once configuration with autotools or CMake is complete in the build directory, run the following to build the library:
  - Compile MOAB and supported tools: `make -j4`
  - Verify configuration and build setup: `make check`
- Next to install the compiled libraries, headers and tools, run `make install`
- You can now use the `makefile` generated under the `build/examples` folder and modify it to compile downstream code with MOAB dependency

### **Python based configuration workflow**

- Please ensure you have Python3 installed locally.
- Run `python3 -m pip install .` in the top source directory to install MOAB in your Python environment.
- If you would like to override the compiler used by default, use the following methods to override:
  - Add environment variable `SKBUILD_CMAKE_ARGS="-DCMAKE_C_COMPILER=mpicc;-DCMAKE_CXX_COMPILER=mpicxx;-DCMAKE_Fortran_COMPILER=mpif90"`, separated by semicolon, before running pip.
  - By directly passing the compiler command, use `pip install . -C/--config-settings=cmake.args=-DSOME_DEFINE=ON;-DOTHER=OFF`

There are many other ways available to configure the build, please refer to the [Scikit Build Core documentation](https://scikit-build-core.readthedocs.io/) for more details.

### Conan
Conan is a python-based tool for managing 3rd-party dependencies in applications that use them. It simplifies the download and installation
of these dependencies, and the specification of the proper locations and build options for their use in building applications.
Conan can be viewed as a pre-processing tool that feeds information into the rest of an application's configuration logic that
is specified using normal CMake language.

For general information on conan, see https://docs.conan.io/2/. This implementation uses version 2 of conan.

Using conan requires python3, so make sure that is installed before proceeding. Then, to install conan, execute:
```bash
      pip install conan
      conan profile detect
```
On Linux, this will put a conan executable into ${HOME}/.local/bin, and create a default profile for building dependencies; make sure
the bin directory is in your PATH.

MOAB's conan recipe creates either a "dbg" or "opt" build directory, depending on whether a Debug or Release build is requested, resp.
Starting from the top-level MOAB directory, execute the following (using either Debug/dbg or Release/opt):
```bash
      conan install . -s build_type=[Debug|Release] --build=missing
      cd [dbg|opt]
      cmake .. -DCMAKE_TOOLCHAIN_FILE=cmake/conan_toolchain.cmake -DCMAKE_BUILD_TYPE=[Debug|Release]
      make -j 8
```

By default, conan-based builds add a requirement for HDF5, and download/build a local version of the library for
linking to MOAB. To disable this, use "-o hdf5=False" on the conan install command.

If a parallel build is required, add "-o parallel=True" to the conan install command, AND ADD THE FOLLOWING COMMAND AFTER
CHANGING INTO THE BUILD DIRECTORY (dbg or opt):
```bash
      source cmake/conanrun.sh
```
This changes the PATH to include the location of the MPI-enabled compilers (mpicc, mpicxx, mpif90). To undo those environment changes,
if desired, use the command:
```bash
      source cmake/deactivate_conanrun.sh
```

## Language Bindings

Even though the MOAB library is written in C++ language (conforming to the C++14 standard), several partial bindings and interfaces are available for other languages.

- **C/Fortran**: You can use the iMOAB interface to load, manipulate and query unstructured meshes in memory

  - Supports both serial and parallel invocation under one interface. MOAB needs to be configured using `--with-mpi` option.
  - Supports ability to migrate meshes and tags between processes
  - Supports capability to compute remapping weights for Climate science applications

  Note that the **ITAPS iMesh** interfaces are now deprecated and we encourage users to directly use MOAB or iMOAB interfaces if possible.

- **Python3**: The Python bindings for MOAB can be enabled when installing MOAB through `pip3 install .`
  - Supports access to the structured grid interfaces.
  - Supports queries and access to Entities using a true-Pythonic implementation flavor.
  - Utilizes Cython to provide flexible bindings without sacrificing runtime performance.
  - Only supports serial computations for now. Parallel implementation using MPI4Py is underway.

### Third-party bindings

- **C#**: This contributed source is developed and maintained by Qingfeng Xia, UKAEA 2021. It is distributed under the same LGPLv3 license as MOAB.
  - The open-source repository containing C# interfaces are available in [MOABSharp Bitbucket repository](https://bitbucket.org/qingfengxia/moabsharp).
  - Supports builds on .NET Core 3.1 under Ubuntu 20.04, and .NET framework 4.x under Windows 10-64bit (target on "netstandard2").
  - Detailed documentation and supported features are listed in the [MOABSharp README file](https://bitbucket.org/qingfengxia/moabsharp/src/dev/README.md).

## Bugs, Correspondence, Contributing

MOAB is distributed under LGPL(v3) licensing, and we encourage users to submit bug reports (and, if possible, fixes) directly on the [GitHub issue tracker](https://github.com/sigma-toolkit/MOAB/issues). Optionally, users can email and discuss the issue with developers at [moab-dev@mcs.anl.gov](mailto:moab-dev@mcs.anl.gov). Also refer to [FAQ](FAQ.md) for some commonly asked questions and their resolutions.

MOAB follows a fully transparent, open-source development workflow (refer to our [Code of Conduct](CODE_OF_CONDUCT.md) for further information), and we welcome all contributions that enhance the feature sets provided by MOAB. If you would like to contribute to MOAB, please submit your changes through pull request (PR) using a GitHub fork of [MOAB](https://github.com/sigma-toolkit/MOAB) (refer to [CONTRIBUTING.md](CONTRIBUTING.md) for more details), or send us patches that you would like merged upstream. Users are also encouraged to check [SIGMA-MOAB] documentation pages for news and updates.

## Citing MOAB

If you use MOAB for your research, please use the following bibtex entries for the software AND the original report to cite us.

```bibtex
@software{mahadevan_2026_25222159,
  author       = {Mahadevan, Vijay and
                  Grindeanu, Iulian and
                  Shriwise, Patrick and
                  Wilson, Paul and
                  Jacob, Robert},
  title        = {Mesh Oriented datABase (MOAB) v5.7.0},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {5.7.0},
  doi          = {10.5281/zenodo.25222159},
  url          = {https://doi.org/10.5281/zenodo.25222159},
}

@software{moab521_2020,
  author       = {Mahadevan, Vijay and
                  Grindeanu, Iulian and
                  Jain, Rajeev and
                  Shriwise, Patrick and
                  Wilson, Paul},
  title        = {MOAB v5.2.1},
  month        = aug,
  year         = 2020,
  publisher    = {Zenodo},
  version      = {5.2.1},
  doi          = {10.5281/zenodo.2584862},
  url          = {https://doi.org/10.5281/zenodo.2584862}
}

@techreport{moab_2004,
  author = {Tautges, T. J. and Meyers, R. and Merkley, K. and Stimpson, C. and Ernst, C.},
  type = {{SAND2004-1592}},
  title = {{MOAB:} A Mesh-Oriented Database},
  institution = {Sandia National Laboratories},
  month = apr,
  year = {2004},
  note = {Report}
}
```

Additionally, if you would like us to highlight your application, library or tool that uses MOAB, please contact the developers for more information.

[NetCDF]: http://www.unidata.ucar.edu/software/netcdf/
[HDF5]: https://www.hdfgroup.org/HDF5/
[SIGMA-MOAB]: http://sigma.mcs.anl.gov/moab-library
