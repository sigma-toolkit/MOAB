# Installing MOAB with `install-moab.sh`

`install/install-moab.sh` is the single entry point for building MOAB together
with the third-party libraries (TPLs) it needs. It builds whatever TPLs you do
not supply, configures, builds and installs MOAB, and verifies the result.
Designed for HPC clusters: portable across Linux/macOS, robust against
transient network and TPL build failures, resumable across runs, and capable
of self-correcting common configuration problems before they cascade.

Two profiles select the environment (see [Profiles](#profiles---profile)):
`--profile=standalone` (default) trusts the environment you have loaded;
`--profile=e3sm` loads the modules and variables E3SM uses for the machine
and compiler, from E3SM's `cime_config/machines/config_machines.xml`. A
machine database (`--machine`, `--compiler`, `--list-machines`) identifies
supported HPC systems. `--print` shows the resolved configuration without
building; `suggest_configuration.sh` at the top of the MOAB tree wraps it
with host checks.

---

## Contents

1. [What the script does](#what-the-script-does)
2. [Prerequisites](#prerequisites)
   - [Third-party libraries (TPLs)](#third-party-libraries-tpls)
3. [Standalone distribution (no MOAB checkout required)](#standalone-distribution-no-moab-checkout-required)
4. [Quick start](#quick-start)
5. [Machine database](#machine-database)
6. [Directory layout](#directory-layout)
7. [All command-line options](#all-command-line-options)
8. [All environment variables](#all-environment-variables)
9. [Compiler resolution rules](#compiler-resolution-rules)
10. [MPI wrapper validation](#mpi-wrapper-validation)
11. [MOAB source management](#moab-source-management)
12. [TPL build pipeline](#tpl-build-pipeline)
13. [Build-system selection (CMake vs autotools)](#build-system-selection)
14. [Resume behavior and incremental rebuilds](#resume-behavior)
15. [Failure remediation](#failure-remediation)
16. [Cray PrgEnv detection](#cray-prgenv-detection)
17. [Dry-run mode](#dry-run-mode)
18. [Verification](#verification)
19. [Logging and live progress](#logging-and-live-progress)
20. [Exit codes](#exit-codes)
21. [Common workflows](#common-workflows)
22. [Troubleshooting](#troubleshooting)

---

## What the script does

A single invocation performs, in order:

1. Parse and validate arguments.
2. Resolve C/C++/Fortran compilers from `--cc/--cxx/--fc/--f77`, `MPI_ROOT`,
   PATH, or environment (in that priority).
3. Compile-and-link a tiny MPI program with each compiler to validate the
   wrapper (skippable).
4. Clone or update the MOAB source tree from `main` (or a chosen branch).
5. With `--build-system=autotools` only: run `autoreconf -fi` to bootstrap
   MOAB's autotools build (if `configure` is missing).
6. Build each TPL that is not supplied into its own prefix (which TPLs depends
   on the profile and options; see [Third-party libraries](#third-party-libraries-tpls)).
   For example, `eigen3` (header-only) is a tarball whose headers are copied,
   `zoltan` is configured and built with autotools, and `tempestremap` is a
   shallow `git clone` of its `master` branch, then configured and built.
   Each TPL has its own per-phase log file, retry budget, and remediation
   logic.
7. Configure MOAB (CMake by default, or the deprecated autotools build)
   against the supplied and pre-built TPL prefixes.
8. Build and install MOAB.
9. Verify the install by checking for known headers and libraries.

On a re-invocation, the script automatically skips work that's already
done and only rebuilds what changed (see [Resume behavior](#resume-behavior)).

---

## Prerequisites

### Required on the host

| Tool | Used for | How the script reacts if missing |
|---|---|---|
| `bash` (≥3.2) | the script itself | shebang failure |
| `git` | cloning MOAB & TempestRemap | hard error in `prepare_moab_source` |
| `curl` or `wget` | TPL tarball downloads | hard error during prefetch |
| `cmake` (≥3.20) | building MOAB (the default build system) and METIS/ParMETIS | hard error in early validation; an older cmake is rejected before MOAB is configured |
| `tar`, `make`, `autoreconf` | building TPLs, and MOAB with `--build-system=autotools` | hard error at the relevant step |
| C / C++ / Fortran MPI wrappers | building everything | MPI validation step rejects, with the actual compiler error printed |

### Required environment

Nothing beyond a working compiler toolchain (MPI wrappers unless
`--serial-build`). Every third-party library (TPL) is either taken from a
pre-installed root you point at, **built on demand** under
`$TPL_PREFIX/<tpl>`, or left out. See
[Third-party libraries (TPLs)](#third-party-libraries-tpls).

| Variable | Required? | What for |
|---|---|---|
| `MPI_ROOT` | optional | MPI install root. If set, `$MPI_ROOT/bin/mpicc` etc. are preferred. If not set, the script falls back to PATH or, on Cray, `cc/CC/ftn`. Ignored (with a warning) under `--serial-build`. |
| `<TPL>_PATH`, `<TPL>_DIR`, `<TPL>_ROOT` for `EIGEN`/`EIGEN3`, `HDF5`, `NETCDF`/`NETCDF_C`, `PNETCDF`, `METIS`, `PARMETIS`, `ZOLTAN`, `TEMPESTREMAP` | optional | Pre-installed TPL roots, or the keywords `download` / `no`. `*_PATH` overrides `*_DIR` overrides `*_ROOT`. |

## Third-party libraries (TPLs)

| TPL | Env var stem(s) | Built by default: `standalone` | `e3sm` profile | Built on demand |
|---|---|---|---|---|
| `eigen3` | `EIGEN`, `EIGEN3` | yes | yes | Eigen 3.4.0 (headers + `Eigen3Config.cmake`) |
| `hdf5` | `HDF5` | yes | no (machine modules) | HDF5 1.14.3 (parallel unless `--serial-build`, with HL, no szip) |
| `netcdf` | `NETCDF`, `NETCDF_C` (+ legacy `NETCDFROOT`) | no | no (machine modules) | NetCDF-C 4.9.2 (NetCDF-4 on HDF5; DAP/NCZarr/plugins off) |
| `pnetcdf` | `PNETCDF` | no | yes (MPI only) | PnetCDF 1.12.3 (C library) |
| `metis` | `METIS` | yes | no | METIS 5.1.0 (CMake) |
| `parmetis` | `PARMETIS` | no | no | ParMETIS 4.0.3 + its bundled METIS (CMake) |
| `zoltan` | `ZOLTAN` | no | yes (MPI only) | Zoltan 3.9.1 (PIC; with ParMETIS when enabled) |
| `tempestremap` | `TEMPESTREMAP` | no | yes | TempestRemap master (with NetCDF I/O when NetCDF is enabled) |

"Built by default" means built on demand unless a root is given or the TPL is
disabled; every other TPL is optional and only used when you give a root or
request it. A default build yields to what you supply: with your own NetCDF,
its own HDF5 is used (derived from its `nc-config`), and with your own
ParMETIS, the METIS inside its root.

Each stem is read from the environment as `<STEM>_PATH`, `<STEM>_DIR` and
`<STEM>_ROOT`, and **`*_PATH` overrides `*_DIR` overrides `*_ROOT`** (e.g.
`HDF5_PATH` > `HDF5_DIR` > `HDF5_ROOT`; for NetCDF, `NETCDF_PATH` >
`NETCDF_C_PATH` > `NETCDF_DIR` > ... > `NETCDF_ROOT` > `NETCDF_C_ROOT` >
`NETCDFROOT`). When more than one is set, the winner is reported. A value that
is not itself an install root, such as a CMake-style `HDF5_DIR=<prefix>/lib/cmake/hdf5`
or `<prefix>/lib`, is mapped back to the install prefix (up to four levels up).

MOAB itself can be built with either build system against the same TPLs:
`--build-system=cmake` (default) or `--build-system=autotools`, or the
shortcuts `--cmake` / `--autotools` (env: `BUILD_SYSTEM`). The autotools
build is deprecated as of MOAB 5.7.0 and will be removed in the next
release; selecting it prints a warning.

Per-TPL flags (`<tpl>` as above; `eigen`, `netcdf-c`, `parallel-netcdf` also accepted):

| Flag | Meaning |
|---|---|
| `--<tpl>-root=PATH`, `--with-<tpl>=PATH` | use the pre-installed copy at `PATH` |
| `--download-<tpl>`, `--with-<tpl>=download`, env `<TPL>_ROOT=download` | build it on demand |
| `--without-<tpl>`, `--with-<tpl>=no`, env `<TPL>_ROOT=no` | leave it out |
| `--with-<tpl>` | enable: use the env-var root if one is set, otherwise build |
| `--download-all` | build every TPL that has no root and isn't disabled (MPI-only TPLs are skipped under `--serial-build`) |
| `--with-e3sm-tpls` | also build the E3SM stack (`eigen3`, `pnetcdf`, `zoltan`, `tempestremap`) by default under the standalone profile |
| `--without-e3sm-tpls` | don't build the E3SM stack by default |
| `--without-default-tpls` | build no TPL by default: bare MOAB plus whatever roots / `--download-*` you give |
| `--tpl-archives-dir=PATH` | tarball cache (default `$BUILD_DIR/tpl-archives`); pre-seed it to build offline; safe to share between concurrent runs |
| `--extra-<tpl>=ARGS` | extra configure (or, for METIS/ParMETIS, cmake) args for that TPL's on-demand build |

**Precedence:** command-line flag > your environment > `--profile=e3sm`
values > default. Under `--profile=e3sm`, a root you exported yourself is
kept even if the E3SM environment sets a different one (with a warning).
A root that equals the script's own `$TPL_PREFIX/<tpl>` stays
script-managed, so it keeps being rebuilt when its configuration changes.

**Dependencies are resolved automatically:**

- `tempestremap` needs `eigen3`: Eigen3 is built if not given; disabling it explicitly is an error.
- with the CMake build (the default), `pnetcdf` needs `netcdf` (MOAB's CMake build
  only compiles its NetCDF reader layer when NetCDF-C is enabled); NetCDF-C is
  built with a warning unless it was disabled explicitly, which is an error.
- `netcdf` needs `hdf5`: building NetCDF also builds HDF5 unless an HDF5 root
  is given; a pre-installed NetCDF needs `HDF5_ROOT`, or one derivable from its
  `nc-config`.
- `parmetis` needs `metis`: a ParMETIS build installs its bundled METIS 5.1.0 in
  the same prefix; a pre-installed ParMETIS root that contains `metis.h`
  provides METIS too, otherwise METIS is built.
- `zoltan` is built against ParMETIS when ParMETIS is enabled, and
  `tempestremap` with NetCDF/HDF5 I/O when NetCDF is enabled.

**Validation:** user-supplied roots must exist and contain the TPL's header
(e.g. `include/hdf5.h`; for Eigen any of `include/eigen3/Eigen/Dense`,
`Eigen/Dense`, `include/Eigen/Dense`); HDF5/NetCDF-C must be parallel builds
(serial ones under `--serial-build`) as reported by `libhdf5.settings` /
`nc-config` (or `include/netcdf_meta.h` when an install ships no `nc-config`,
as Debian/Ubuntu's MPI NetCDF packages do). `--dry-run` / `--print` only warn, so you can preview another
machine's configuration.

**Rebuild on change:** each on-demand TPL records a fingerprint of its
version, compilers, serial/parallel mode, shared/static choice,
`--extra-<tpl>` args and the TPLs it links against. If any of that changes,
the TPL is wiped and rebuilt, and so is everything built on top of it,
including MOAB.

Examples:

```bash
# Everything from source (no modules needed beyond MPI)
./install/install-moab.sh --download-all

# Site HDF5/NetCDF/PnetCDF, everything else built
HDF5_ROOT=/opt/hdf5 NETCDF_ROOT=/opt/netcdf PNETCDF_ROOT=/opt/pnetcdf ./install/install-moab.sh

# Site HDF5, but build a matching NetCDF-C on top of it, plus ParMETIS
./install/install-moab.sh --hdf5-root=/opt/hdf5 --download-netcdf --download-parmetis

# Bare MOAB (no TPLs at all), serial
./install/install-moab.sh --serial-build --without-default-tpls
```

---

## Standalone distribution (no MOAB checkout required)

The `install/` directory is **fully self-contained**. You can give just
this directory to a user — the script clones MOAB itself into the build dir
on first run. Required on the user's side:

- `bash` ≥ 3.2, `git`, `curl` (or `wget`), `tar`, `make`, `autoreconf`
- `python3` — **only if `--profile=e3sm`** is used. Any Python 3 works via
  the bundled `scripts/e3sm_env.py` fallback; Python ≥ 3.9 additionally
  unlocks the preferred `query_machine_env` tier (see
  [E3SM env resolution](#e3sm-env-resolution)). Not needed for
  `--profile=standalone`.
- A working compiler + MPI toolchain. HDF5 / NetCDF / PnetCDF / METIS /
  ParMETIS can come from modules / Spack / system packages, or be built on
  demand (`--download-<tpl>`, `--download-all`); building METIS/ParMETIS needs
  `cmake`.

### Four ways to distribute the installer

#### 1. One-liner via `install-bootstrap*.sh` (recommended for end users)

Two thin, self-fetching wrapper scripts, so general MOAB users don't
download E3SM-only extras they'll never use:

- **`install/install-bootstrap.sh`** — general-purpose / standalone users.
  Fetches `install-moab.sh` + `INSTALL-MOAB.md` only.
- **`install/install-bootstrap-e3sm.sh`** — E3SM users. Also fetches
  `scripts/e3sm_env.py` + `CONTRIBUTING-MACHINES.md`, defaults to
  `--profile=e3sm` (an explicit `--profile=standalone` later in your args
  still wins), and validates `--e3sm-root`/`$E3SM_ROOT` **before** touching
  the network, so a missing checkout fails fast with a clear message.

Both share one fetch/cache/retry implementation
(`install/scripts/bootstrap-common.sh`, fetched automatically alongside
the rest of `install/`), so they behave identically apart from the file
list and the E3SM defaults/validation above.

```bash
# General / standalone (the full one-liner, copy-pasteable):
curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh \
    | bash -s -- --machine=auto --hdf5-root=$HDF5_ROOT \
                 --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH

# E3SM users:
curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap-e3sm.sh \
    | bash -s -- --e3sm-root=$E3SM_ROOT --machine=pm-cpu
```

The `bash -s --` is required to pass args after the pipe; everything after
`--` is forwarded to either the bootstrap (its own `--bootstrap-*` flags)
or `install-moab.sh` (everything else). Re-runs reuse the cached
`install/` directory in `$PWD/install/`.

#### Configuration (CLI flags or env vars; flags survive the pipe)

| Flag | Env var | Default | Purpose |
|---|---|---|---|
| `--bootstrap-repo=URL` | `INSTALL_MOAB_REPO_RAW_URL` | `https://raw.githubusercontent.com/sigma-toolkit/MOAB` | Raw-URL base; override for a fork (scripts always come from its `main` branch) |
| `--bootstrap-dir=PATH` | `INSTALL_MOAB_DIR` | `$PWD/install` | Where to download `install/` |
| `--bootstrap-refresh` | `INSTALL_MOAB_REFRESH=yes` | off | Force re-download even if cache present |

> ⚠️ **Use flags, not env vars, with the curl|bash pattern.**
> `INSTALL_MOAB_REPO_RAW_URL=... curl ... | bash -s -- ...` does **NOT** work —
> the env var applies to `curl`, not to the piped `bash`. Use
> `--bootstrap-repo=...` after `bash -s --` instead.

> ⚠️ **GitHub raw URLs are CDN-cached.** A fresh `git push` may take a
> few minutes to propagate; until then the curl|bash one-liner can fetch
> a stale `install-bootstrap.sh`. The bootstrap itself appends a
> cache-bust query string (`?cb=<unix-ts>`) to its internal fetches so
> *those* are always fresh — but the bootstrap **fetched by the
> one-liner** can still be stale until the CDN refreshes. If you just
> pushed to `main`, append `?cb=$RANDOM` to the curl URL too:
>
> ```bash
> curl -fsSL "https://.../install/install-bootstrap.sh?cb=$RANDOM" \
>     | bash -s -- --machine=auto
> ```

#### Common examples

```bash
# Default: install from main (the canonical GitHub repo)
curl -fsSL https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh \
    | bash -s -- --machine=auto --hdf5-root=$HDF5_ROOT \
                 --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH

# Use a fork (its main branch; --bootstrap-repo must match the URL the
# bootstrap was fetched from)
curl -fsSL https://raw.githubusercontent.com/myuser/MOAB/refs/heads/main/install/install-bootstrap.sh \
    | bash -s -- --bootstrap-repo=https://raw.githubusercontent.com/myuser/MOAB \
                 --machine=auto

# Cache install/ in $HOME (so multiple build dirs share one copy)
curl -fsSL .../install-bootstrap.sh \
    | bash -s -- --bootstrap-dir=$HOME/.local/share/moab-installer \
                 --machine=auto

# Save the bootstrap and inspect before running (recommended for
# first-time use on sensitive systems)
curl -fsSLo install-bootstrap.sh \
    https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install/install-bootstrap.sh
less install-bootstrap.sh
bash install-bootstrap.sh --machine=auto --dry-run
```

The bootstrap requires `bash` ≥ 3.2 and either `curl` or `wget`. Everything
else is fetched + checked when needed. Verified end-to-end on macOS via a
local HTTP server.

> ⚠️ **`curl | bash` security note.** The pattern is convenient but blindly
> executes whatever the URL serves. For first-time use on a sensitive
> system, fetch into a file first (`curl -fsSLo install-bootstrap.sh ...`),
> inspect, then run. The bootstrap itself only fetches into the configured
> `INSTALL_MOAB_DIR` and exec's `install-moab.sh` from there — no other
> side effects.

#### 2. Tarball (simplest manual distribution)

```bash
# On a machine with the MOAB checkout
cd /path/to/moab && tar czf moab-install.tar.gz install/

# Send to user; on their side
tar xzf moab-install.tar.gz
./install/install-moab.sh --machine=auto --hdf5-root=$HDF5_ROOT \
    --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH
```

About 100 KB compressed; trivial to email or drop into a shared filesystem.

#### 3. Git sparse-checkout (no tarball, kept up to date)

```bash
# User runs, no full MOAB clone needed
git clone --depth 1 --filter=blob:none --no-checkout \
    https://github.com/sigma-toolkit/MOAB.git moab-installer
cd moab-installer
git sparse-checkout init --cone
git sparse-checkout set install
git checkout main
./install/install-moab.sh --machine=auto [...]
```

Sparse-checkout pulls only the `install/` directory (~100 KB), but the
checkout is a real git repo — `git pull` updates the install scripts in
place when you ship fixes.

#### 4. Direct file fetch (no git, no bootstrap)

For environments that don't have git available on the install host (rare on
HPC, common in containers), fetch the files directly:

```bash
BASE=https://raw.githubusercontent.com/sigma-toolkit/MOAB/refs/heads/main/install
mkdir -p install/scripts
for f in install-moab.sh INSTALL-MOAB.md CONTRIBUTING-MACHINES.md; do
    curl -fsSLo install/$f $BASE/$f
done
# Only needed for --profile=e3sm (standalone users can skip this line):
curl -fsSLo install/scripts/e3sm_env.py $BASE/scripts/e3sm_env.py
chmod +x install/install-moab.sh install/scripts/e3sm_env.py
./install/install-moab.sh --machine=auto [...]
```

Substitute the canonical raw-file URL for your fork / branch as needed.

### What the script does on a fresh user system

On a user's machine that has nothing but the `install/` directory:

1. **Clones MOAB**: `git clone --branch main --single-branch
   https://github.com/sigma-toolkit/MOAB.git $BUILD_DIR/moab-src`
   (override the URL with `--moab-repo=URL` or branch with `--moab-branch=NAME`).
2. **Bootstraps autotools** (only with `--build-system=autotools`): runs
   `autoreconf -fi` if `configure` is missing.
3. **Downloads + builds the TPLs it needs** into `$TPL_PREFIX/<tpl>/`: by
   default HDF5, METIS and Eigen3 (the E3SM stack -- Eigen3, PnetCDF, Zoltan,
   TempestRemap -- under `--profile=e3sm` or with `--with-e3sm-tpls`), plus any
   you request with `--download-<tpl>` / `--download-all` (HDF5, NetCDF-C,
   METIS, ParMETIS), skipping every TPL you supply a root for. TPL tarballs
   are cached in `$BUILD_DIR/tpl-archives/` (or `--tpl-archives-dir`) and
   re-used across runs.
4. **Configures + builds + installs MOAB** into `$PREFIX_PATH`.

The user never has to clone MOAB by hand or know the TPL versions.

### Verifying the installer on a target machine

Before committing to a real build, the user can sanity-check with no env
vars and no compiles:

```bash
./install/install-moab.sh --list-machines       # shows registered entries
./install/install-moab.sh --self-check          # validates the entry DB
```

For previewing what would happen on the actual machine (no build):

```bash
# After loading their env (modules, etc.):
./install/install-moab.sh --dry-run --machine=auto --profile=standalone
```

---

## Quick start

### Standard cluster (GCC + MPICH/OpenMPI + Spack-built TPLs)

```bash
# Load your environment first so wrappers are on PATH
module load gcc/12 mpich/4.1 hdf5/1.14 netcdf-c/4.9 parallel-netcdf/1.12

# Run the script — clones MOAB into $PWD/moab-src, installs to $PREFIX
mkdir -p /scratch/$USER/moab-build && cd /scratch/$USER/moab-build
/path/to/install-moab.sh \
    --hdf5-root=$HDF5_ROOT \
    --netcdf-root=$NETCDF_C_PATH \
    --pnetcdf-root=$PNETCDF_PATH \
    --prefix=$HOME/install/MOAB
```

### Cray PrgEnv (Frontier, Perlmutter, Aurora, …)

```bash
module load PrgEnv-gnu cray-hdf5-parallel cray-netcdf-hdf5parallel cray-parallel-netcdf

# No --mpi-root needed; Cray detection picks cc/CC/ftn automatically
/path/to/install-moab.sh \
    --hdf5-root=$HDF5_DIR \
    --netcdf-root=$NETCDF_DIR \
    --pnetcdf-root=$PNETCDF_DIR \
    --prefix=/lustre/orion/$USER/install/MOAB
```

### Re-running to update MOAB to latest main

```bash
# Same command as before — script does the right thing:
#   * shallow fetch of main + detached checkout
#   * skip TPLs (already installed)
#   * reconfigure MOAB if HEAD changed (fingerprint differs)
#   * incremental make + make install
/path/to/install-moab.sh \
    --hdf5-root=$HDF5_ROOT \
    --netcdf-root=$NETCDF_C_PATH \
    --pnetcdf-root=$PNETCDF_PATH \
    --prefix=$HOME/install/MOAB
```

### Serial build (no MPI, e.g. a laptop or a login node without MPI)

```bash
# No MPI wrappers, no PNetCDF, no MPI validation. Zoltan is skipped;
# Eigen3 and TempestRemap still build (library-only TempestRemap if
# --hdf5-root/--netcdf-root are also omitted).
module load gcc/13.2.0

/path/to/install-moab.sh --serial-build --prefix=$HOME/install/MOAB

# HDF5/NetCDF-4 are still optional under --serial-build, but if given they
# must be SERIAL builds (not parallel) -- the script validates this via
# libhdf5.settings / nc-config --all and dies with a clear error otherwise.
/path/to/install-moab.sh --serial-build \
    --hdf5-root=$HDF5_ROOT_SERIAL \
    --netcdf-root=$NETCDF_C_PATH_SERIAL \
    --prefix=$HOME/install/MOAB
```

---

## Profiles (`--profile`)

The script supports two audiences via a profile knob:

| Profile | When to use | What changes |
|---|---|---|
| `standalone` (default) | MOAB downstream user; or you want manual control over modules/env. | Trusts your loaded environment as-is. No CIME interaction, no E3SM checkout needed. |
| `e3sm` (opt-in) | You want the same environment E3SM uses for the target machine, with or without a local E3SM checkout. | Sources modules + env vars for the resolved (machine, compiler) pair (see [E3SM env resolution](#e3sm-env-resolution)). `--e3sm-root=PATH`/`$E3SM_ROOT` is optional — the preferred `query_machine_env` tier self-bootstraps E3SM's config from GitHub when it's omitted; it's required only if that tier falls back to the bundled `e3sm_env.py`. Auto-fills `--with-blas=`/`--with-lapack=` from `$BLAS_ROOT`/`$LAPACK_ROOT` if E3SM exposes them. |

E3SM users opt in explicitly with `--profile=e3sm`.

### `--profile=standalone` walk-through (default)

```bash
# Load your env yourself (modules, etc.)
module load gcc/13.2.0 openmpi hdf5 netcdf-c parallel-netcdf

./install/install-moab.sh --machine=auto \
    --hdf5-root=$HDF5_ROOT --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH \
    --prefix=$PWD/installs
```

The machine entry's `standalone_hint` is printed informationally but no
modules are loaded automatically — the script trusts your environment and
proceeds straight to compiler resolution, TPL builds, and MOAB build.

### `--profile=e3sm` walk-through (opt-in)

```bash
# 1. (Optional) point the script at a local E3SM checkout. If you skip this,
#    the preferred query_machine_env tier self-bootstraps E3SM's config from
#    GitHub on first use -- see step 2 below and "E3SM env resolution".
export E3SM_ROOT=$HOME/Code/E3SM

# 2. Load your minimum env (anything else needed beyond what config_machines.xml loads)
#    Typically nothing -- E3SM's XML lists its full module stack

# 3. Opt in to the e3sm profile explicitly
./install/install-moab.sh --profile=e3sm \
    --machine=bebop \
    --hdf5-root=/lcrc/group/e3sm/soft/bebop/hdf5/1.12.3/gcc-13.2.0/openmpi-4.1.8 \
    --prefix=$PWD/installs
```

The script will:
1. Resolve `--machine=bebop` → `MACHINE_META_E3SM_NAME=bebop` (or whatever your entry maps to).
2. Resolve the E3SM environment and `source` its output (this happens under `--dry-run` too — the resolver runs in its own process, so it doesn't pollute your parent shell). This loads modules and exports env vars. Two tiers, tried in order (see [E3SM env resolution](#e3sm-env-resolution) for details):
   - **Default:** the bundled `install/scripts/e3sm_env.py`, reading E3SM's `config_machines.xml`. The XML comes from `--e3sm-root`, then `--e3sm-xml=PATH|URL`, then the cache under `$TPL_PREFIX/.e3sm-cache`, and otherwise is fetched once from `raw.githubusercontent.com/E3SM-Project/E3SM/master/cime_config/machines/config_machines.xml`. No tool is installed on the user's side. With `--e3sm-root` it uses CIME's API when importable; with only an XML it parses the XML directly.
   - **Opt-in:** `--use-query-machine-env` uses a lazily-fetched copy of [vijaysm/e3sm-machine-env](https://github.com/vijaysm/e3sm-machine-env)'s `query_machine_env` (Python ≥ 3.9, `git`, network). If it fails, the default path above is used.
3. Run two adapter shims:
   - If `NETCDF_C_PATH` is unset but `NETCDF_PATH` is set (anlgce-ub22, crux), alias.
   - If `HDF5_ROOT` is unset but `CRAY_HDF5_PARALLEL_PREFIX` is set (Cray PrgEnv), alias.
4. If `BLAS_ROOT` and `LAPACK_ROOT` got set (bebop, improv pattern) and you didn't pass `--extra` / `--extra-tempestremap`, auto-fill them with the right `--with-blas=`/`--with-lapack=` specs (preferring static `lib*.a` when present).
5. **Show you the resolved env and prompt for y/N confirmation** before continuing. Bypass with `--yes` / `-y` / `ASSUME_YES=yes`. Rejects (anything other than `y` or `yes`) exit cleanly with a hint about re-running.
6. Continue with normal compiler resolution, MPI validation, TPL builds, MOAB build/install.

### The confirmation prompt

After step 4 you'll see something like:

```
[install-moab] E3SM env applied. Resolved roots:
[install-moab]   HDF5_ROOT     = /nfs/gce/projects/climate/.../hdf5/...
[install-moab]   NETCDF_C_PATH = /nfs/gce/projects/climate/.../netcdf/...
[install-moab]   PNETCDF_PATH  = /nfs/gce/projects/climate/.../pnetcdf/...
[install-moab]   BLAS_ROOT     = /lcrc/group/e3sm/soft/.../netlib-lapack/...
[install-moab]   LAPACK_ROOT   = /lcrc/group/e3sm/soft/.../netlib-lapack/...
[install-moab] Auto-set --extra-tempestremap from BLAS_ROOT/LAPACK_ROOT
[install-moab] Auto-set --extra (MOAB) from BLAS_ROOT/LAPACK_ROOT

[install-moab] Does this E3SM environment look correct? [y/N]
```

This is the safety net for "wrong machine name" or "wrong compiler family"
mistakes — you spot the bad path immediately rather than 5 minutes later
in a TPL configure log. Type `y` to continue, anything else to abort
cleanly.

Skip the prompt for CI / scripted runs:
```bash
./install-moab.sh --profile=e3sm --machine=bebop --yes ...
# or
ASSUME_YES=yes ./install-moab.sh --profile=e3sm --machine=bebop ...
```

If stdin isn't a tty (you piped the invocation, ran from a CI runner,
etc.) AND you didn't pass `--yes`, the script errors with a clear hint
rather than hanging on `read`.

### E3SM env resolution

Step 2 of the `--profile=e3sm` walk-through above uses one of two resolvers:

1. **`scripts/e3sm_env.py`** (default, bundled with `install/`) — reads
   E3SM's `config_machines.xml`, taken from `--e3sm-root`, then
   `--e3sm-xml=PATH|URL`, then the cache in `$TPL_PREFIX/.e3sm-cache`, and
   otherwise fetched once from
   `raw.githubusercontent.com/E3SM-Project/E3SM/master/cime_config/machines/config_machines.xml`.
   Nothing is installed on the user's side. With `--e3sm-root` it uses
   CIME's API when importable; with only an XML it parses the XML directly.
2. **`query_machine_env`** (opt-in via `--use-query-machine-env`) — a
   lazily-fetched copy of
   [vijaysm/e3sm-machine-env](https://github.com/vijaysm/e3sm-machine-env)
   that calls CIME's `EnvMachSpecific` resolver. Cloned into
   `$TPL_PREFIX/.query-machine-env` (override `QUERY_MACHINE_ENV_DIR`) and
   fast-forwarded on every run. Requires Python ≥ 3.9, `git`, and network.
   It tracks upstream CIME and has broken against it, hence opt-in; on
   failure the default resolver is used.

Both tiers are invoked identically from the orchestrator's point of view
(same `--e3sm-root`/`--machine`/`--compiler` inputs, same sourced-snippet
output contract), so switching tiers never changes which env vars end up
set — only how robustly they're derived. A warning is printed naming which
tier actually ran, e.g. `Loading E3SM env: bebop / gnu (via query_machine_env: ...)`.

| Flag / env var | Default | Purpose |
|---|---|---|
| `--use-query-machine-env` / `USE_QUERY_MACHINE_ENV=yes` | off | Opt in to the `query_machine_env` tool instead of the bundled `scripts/e3sm_env.py`. |
| `--skip-query-machine-env` / `SKIP_QUERY_MACHINE_ENV=yes` | off | Also disables the automatic fetch of `config_machines.xml` (offline use). |
| `QUERY_MACHINE_ENV_REPO` | `https://github.com/vijaysm/e3sm-machine-env` | Repo to clone (override for a fork). |
| `QUERY_MACHINE_ENV_BRANCH` | `main` | Branch to clone/refresh. |
| `QUERY_MACHINE_ENV_DIR` | `$TPL_PREFIX/.query-machine-env` | Where the lazily-fetched checkout lives. |

### `--print` mode

Quiet variant of `--dry-run`: emits **only** the resolved configure
(autotools) or `cmake` command on stdout, no banner, no resume state.
Useful when you want to inspect or hand-edit before running, or to feed
the configure line into a separate workflow.

```bash
./install/install-moab.sh --print --machine=bebop --profile=standalone
# /path/to/moab-src/configure \
#     --with-mpi \
#     CC=mpicc \
#     ...
```

The legacy `suggest_configuration.sh` at the repo root is now a 3-line
shim that delegates here:

```bash
./suggest_configuration.sh --machine=bebop      # equivalent to:
./install/install-moab.sh --print --profile=standalone --machine=bebop
```

---

### Perlmutter: all four E3SM compilers with `--machine=auto`

On Perlmutter, `--machine=auto` detects the CPU partition (`pm-cpu`). When
`--compiler` is a GPU compiler (`gnugpu`, `intelgpu`, `nvidiagpu`) and the
detected CIME machine ends in `-cpu`, the script switches to the `-gpu` sibling
(`pm-gpu`; likewise `muller-*`, `alvarez-*`) if E3SM's `config_machines.xml`
has it. `compiler=` / `mpilib=` attributes in that file are regexes anchored to
the whole value (as in CIME), so `gnu.*` matches `gnu` and `gnugpu`, while
`gnu` matches only `gnu`. Use a separate `--prefix` and `--build-dir` per variant:

```
for c in gnu intel gnugpu intelgpu; do
  install/install-moab.sh --profile=e3sm --machine=auto --compiler=$c --yes \
      --prefix=$PWD/install/$c --build-dir=$PWD/build/$c
done
```

Do not edit `install-moab.sh` while it is running: bash reads scripts
incrementally and the running build will fail.

## Output verbosity

By default the script is **quiet** — it shows only phase milestones, success
markers, warnings, and errors. A typical successful run looks like:

```
[install-moab] >> MOAB orchestration
[install-moab] >> Resume state
[install-moab] >> MPI wrapper validation
[install-moab] >> MOAB source (/path/to/moab-src)
[install-moab] MOAB source ready: HEAD=abc12345 (Recent commit subject line)
[install-moab] >> TPL: eigen3
[install-moab] eigen3: installed at /path/install/MOAB/tpls/eigen3
[install-moab] >> TPL: zoltan
[install-moab] zoltan: installed at /path/install/MOAB/tpls/zoltan
[install-moab] >> TPL: tempestremap
[install-moab] tempestremap: installed at /path/install/MOAB/tpls/tempestremap
[install-moab] >> MOAB configure (cmake)
[install-moab] >> MOAB build (-j8) and install
[install-moab] >> Verification
[install-moab] verification PASSED
[install-moab] >> Done
[install-moab] MOAB installed at: /path/install/MOAB
```

For the full informational firehose — orchestration banner with all resolved
paths, per-file verification details, live tail of every line emitted by the
TPL `configure`/`make`/`make install` runs — pass `--verbose` (or `-v`):

```bash
./install/install-moab.sh --machine=auto --verbose
```

Errors and warnings are always visible in both modes. The trade-off in quiet
mode is that long-running TPL builds don't show progress between phase
milestones; pass `--verbose` if you want to watch the live tail during a
multi-minute build. Set `TAIL_LOGS=yes` to enable the tail without enabling
the rest of the verbose output.

---

## Machine database

The script ships with a registry of currently-supported HPC environments.
Each entry is **pure metadata**: a hostname/env-var match predicate, a default
compiler family, an E3SM machine name (used by `--profile=e3sm` to look up the machine in E3SM's configuration), a
module-load hint string, and a last-validated date. **No TPL paths are
hardcoded** — the user is expected to load modules so that `HDF5_ROOT`,
`NETCDF_C_PATH`, and `PNETCDF_PATH` are set in the environment before
invoking the script, or use `--profile=e3sm`, which loads them from
`config_machines.xml`.

### Listing entries

```bash
$ install-moab.sh --list-machines
Registered machines:

  NAME         E3SM_NAME      DEFAULT SUPPORTED                 LAST-VALIDATED
  ----         ---------      ------- ---------                 --------------
 *bebop        bebop          gnu     gnu,intel                 2026-05-08
  improv       improv         gnu     gnu,intel,aocc            TBD
  crux         crux           gnu     gnu,cray,nvhpc            TBD
  gce          anlgce-ub22    gnu     gnu,intel                 2026-05-08
  perlmutter   pm-cpu         gnu     gnu,intel,nvidia,aocc     2026-05-08
  pmgpu        pm-gpu         nvidia  gnu,nvidia                TBD

  * = auto-detected on this host
```

`TBD` entries are stubs that have not yet been validated against a real build.
They are still selectable via `--machine=NAME`; please report failures so the
entry can be promoted (or fixed).

### Beyond the curated list: any E3SM CIME machine works

The 6 entries above are convenience entries — hand-tuned defaults,
auto-detection predicates, validation dates. **Under `--profile=e3sm`,
`--machine=NAME` will accept *any* `MACH=` value from E3SM's
`cime_config/machines/config_machines.xml`** (40+ machines including
frontier, anvil, chrysalis, polaris, aurora, alvarez-cpu/gpu, jlse, etc.):

- **With `--e3sm-root` set:** `NAME` is checked against your local checkout's
  XML before proceeding, so a typo is caught immediately with the hint below.
- **Without `--e3sm-root`:** there's no local XML to check against, so `NAME`
  is passed straight through to the `query_machine_env` tier, which
  self-bootstraps its own copy of the XML and validates it there instead —
  a bad name still fails, just one step later and with that tool's own
  error message.

Either way, install-moab.sh synthesizes a minimal entry on the fly:

- `MACHINE_META_E3SM_NAME` = the requested name (assumed to match CIME's `MACH=`)
- `MACHINE_META_DEFAULT_COMPILER` = first `<COMPILERS>` entry in the XML
- `MACHINE_META_SUPPORTED_COMPILERS` = full `<COMPILERS>` list
- `MACHINE_META_LAST_VALIDATED` = `auto-discovered`
- The orchestration banner notes that the entry was synthesized

Use the long-form list to see what's available:

```bash
$ install-moab.sh --list-machines --e3sm-root=$E3SM_ROOT
Registered machines:                  # the 6 curated ones
  ...

E3SM CIME-known machines (use any via --machine=NAME --profile=e3sm):
  NAME                   COMPILERS
  alvarez-cpu            intel,gnu,nvidia,amdclang
  alvarez-gpu            gnugpu,gnu,nvidiagpu,nvidia
  anvil                  intel,gnu
  aurora                 oneapi-ifxgpu,oneapi-ifx
  chrysalis              intel,gnu,oneapi-ifx
  frontier               craygnu-mphipcc,craycray-mphipcc,...
  jlse                   oneapi-ifx,oneapi-ifxgpu,gnu
  polaris                gnu,nvhpc,nvhpcgpu
  sunspot                oneapi-ifxgpu,oneapi-ifx
  ...
```

Then build with the auto-discovered entry — same flags as a curated
machine, no DB edit required:

```bash
install-moab.sh --machine=anvil:intel --profile=e3sm --e3sm-root=$E3SM_ROOT --yes
```

The build still uses the same [tiered env resolution](#e3sm-env-resolution)
to source modules and env vars — the only difference is install-moab.sh
trusts CIME's `MACH=` list rather than its own curated list. If a machine is one you build
on regularly, consider adding a curated entry per
[CONTRIBUTING-MACHINES.md](CONTRIBUTING-MACHINES.md) so future runs get
auto-detection, custom notes, and a tracked validation date.

If `--machine=NAME` isn't curated and `--e3sm-root` **is** set but `NAME`
isn't in that checkout's XML, the script errors with a clear hint instead of
passing it through:

```
[install-moab] ERROR: unknown machine: foobar
  (try --list-machines --e3sm-root=PATH for the full CIME list)
```

(Without `--e3sm-root`, there's nothing local to check `NAME` against, so
install-moab.sh can't distinguish a typo from a valid-but-uncurated machine
at this stage — it always passes `NAME` through, and `query_machine_env`
reports the error if it turns out to be wrong.)

#### `perlmutter` vs `pmgpu`

Perlmutter has CPU and GPU partitions sharing the same login nodes, so
auto-detection can't pick between them. The default behavior:

| Invocation | Selects | E3SM machine name | Default compiler |
|---|---|---|---|
| `--machine=auto` (on Perlmutter) | `perlmutter` | `pm-cpu` | `gnu` |
| `--machine=perlmutter` | `perlmutter` | `pm-cpu` | `gnu` |
| `--machine=pmgpu` | `pmgpu` | `pm-gpu` | `nvidia` |

GPU users **must** pass `--machine=pmgpu` explicitly. The registry name uses
`pmgpu` (no dash) because bash function names can't reliably contain `-`;
the original CIME name `pm-gpu` is preserved in the entry's
`MACHINE_META_E3SM_NAME` for the e3sm profile lookup. Same trick applied for
ANL/GCE: registry name `gce`, E3SM name `anlgce-ub22`.

For `--machine=pmgpu --compiler=gnu`, you'll get a GPU-partition build with
GNU compilers (valid for non-CUDA code paths). Default `--compiler=nvidia`
gives the typical CUDA-enabled build.

### Selecting an entry

| Invocation | Behavior |
|---|---|
| (no flag) | same as `--machine=auto` |
| `--machine=auto` | iterate registered `match()` predicates; use the first that returns 0. Failing that, look the host up in E3SM's `config_machines.xml` (`MACH` name, `<NODENAME_REGEX>`, then the generic `<OS>` entry — `mac` on Darwin, `linux-generic` on Linux) |
| `--machine=NAME` | force a specific entry; error if `NAME` isn't registered (with `--profile=e3sm`, any name present in the resolved `config_machines.xml` is accepted) |
| `--compiler=NAME` | override the entry's `default_compiler`; warn if not in `supported_compilers` |
| `--e3sm-xml=PATH\|URL` | `config_machines.xml` directly (file, or URL fetched once and cached under `$TPL_PREFIX/.e3sm-cache`), for hosts without an E3SM checkout; `MOAB_NO_E3SM_XML_FETCH=yes` disables fetching |

With `--profile=e3sm` and no `--e3sm-root`, the XML is taken from
`--e3sm-xml`/`$E3SM_XML`, then the fetch cache, then fetched from the E3SM
GitHub repo. A matched entry with no `<modules>` block (`mac`,
`linux-generic`, …) has no CIME environment to load: rather than failing,
the script prints a suggested explicit configuration (e.g.
`--profile=e3sm --machine=mac:gnu`, or `--profile=standalone`), probes the
host for reusable local TPL installs (`nc-config`/`h5cc`/`mpicc` on PATH,
Homebrew, `/opt`, `/usr/local`), and builds whatever is missing on demand.
Explicit flags and `<TPL>_ROOT` env vars always override probed roots.

### What a match looks like

The orchestration banner reports the resolved machine before any TPL or MOAB
work begins:

```
[install-moab] Machine         : bebop (compiler family: gnu; last-validated: 2026-05-08)
[install-moab] Module hint     : module load gcc/13.2.0 openmpi/4.1.8 hdf5/1.12.3 netcdf-c parallel-netcdf
[install-moab] Machine notes   : Site-installed netlib BLAS/LAPACK at /lcrc/group/e3sm/soft/... (use --extra to point MOAB/TempestRemap at it; see below)
```

If no entry matches, the banner says so and the script continues in generic
mode (same behavior as before the database existed):

```
[install-moab] Machine         : (none detected; pass --machine=NAME or --list-machines to see options)
```

### Adding a new machine entry

In `install/install-moab.sh`, define two functions and append to `MACHINE_REGISTRY`.
Template:

```bash
machine_<name>_match() {
    [[ "${LMOD_SYSTEM_NAME:-}" == "<name>" ]] && return 0
    [[ "$(_hn)" == <hostname-prefix>* ]]
}
machine_<name>_meta() {
    MACHINE_META_E3SM_NAME="<name in config_machines.xml, or empty>"
    MACHINE_META_DEFAULT_COMPILER="gnu"           # or intel, cray, nvhpc, aocc, nvidia
    MACHINE_META_SUPPORTED_COMPILERS="gnu,intel"
    MACHINE_META_STANDALONE_HINT="module load gcc openmpi hdf5 netcdf-c parallel-netcdf"
    MACHINE_META_LAST_VALIDATED="TBD"             # promote to YYYY-MM-DD after a successful build
    MACHINE_META_NOTES=""                          # optional, e.g. Cray PrgEnv quirks
}

# add to the registry list near the top of the database block:
MACHINE_REGISTRY="bebop improv crux gce perlmutter <name>"
```

Validate via `install-moab.sh --dry-run --machine=<name>` (no real build needed
for the resolution step). Promote `last_validated` to a date once a real build
on the target machine completes successfully.

### Why no paths

The old `suggest_configuration.sh` (before it became a wrapper around this script) had hardcoded paths for
six retired machines (vesta, mira, blogin, theta, cori, edison), all of which
silently misdirected users for years. The lesson: machine path data ages
faster than this script does. The database therefore only **detects the
machine and prints hints**; `--profile=e3sm` delegates path resolution to
E3SM's `config_machines.xml`, which is maintained by the E3SM team and is
already the source of truth for E3SM builds.

---

## Directory layout

With `--build-dir=/scratch/me/build` and `--prefix=$HOME/install/MOAB`:

```
/scratch/me/build/                               BUILD_DIR
├── moab-src/                                    MOAB clone (script-managed)
├── tpl-archives/                                cached TPL tarballs (re-used across runs)
├── tpl-work/
│   ├── eigen3/src/                              extracted Eigen sources
│   ├── zoltan/{src,build}/                      Zoltan sources + out-of-tree build dir
│   └── tempestremap/{src,build}/                TempestRemap clone + out-of-tree build dir
├── tpl-logs/
│   ├── config_<tpl>.log                         per-phase per-TPL logs
│   ├── build_<tpl>.log
│   └── install_<tpl>.log
└── moab/                                        MOAB's own out-of-tree build dir
    ├── Makefile (autotools) or CMakeCache.txt (cmake)
    ├── config.status
    └── .install-moab.config_fingerprint         used for resume detection

$HOME/install/MOAB/                              PREFIX_PATH
├── tpls/                                        TPL_PREFIX (default: $PREFIX_PATH/tpls)
│   ├── eigen3/include/eigen3/Eigen/Dense
│   ├── zoltan/{include/zoltan.h, lib/libzoltan.*}
│   └── tempestremap/{include/TempestRemapAPI.h, lib/libTempestRemap.*}
├── include/moab/Core.hpp
└── lib/libMOAB.{a,so,dylib}
```

`BUILD_DIR` defaults are situational:

- **No `--src-dir` and no `--build-dir`** → `BUILD_DIR=$PWD/moab-build`,
  `MOAB_SRC_DIR=$BUILD_DIR/moab-src` (script-managed clone)
- **`--src-dir=PATH` set** → `BUILD_DIR=$MOAB_SRC_DIR/build-e3sm` (next to user's source)
- **`--build-dir=PATH` set** → `MOAB_SRC_DIR=$BUILD_DIR/moab-src` unless also overridden

---

## All command-line options

### Source and install paths

| Flag | Default | Description |
|---|---|---|
| `--prefix=PATH` | `$HOME/install/MOAB` | MOAB install prefix |
| `--tpl-prefix=PATH` | `$PREFIX_PATH/tpls` | Where TPLs install (each in its own subdir) |
| `--build-dir=PATH` | `$PWD/moab-build` (or `$MOAB_SRC_DIR/build-e3sm` if `--src-dir` set) | All build artifacts root |
| `--src-dir=PATH` | `$BUILD_DIR/moab-src` (script-managed) | Use this MOAB checkout. **No git operations performed.** |

### Source management

| Flag | Default | Description |
|---|---|---|
| `--moab-repo=URL` | `https://github.com/sigma-toolkit/MOAB.git` | Git remote for MOAB |
| `--moab-branch=NAME` | `main` | Branch to track |
| `--no-source-update` | off | Skip `git fetch + reset --hard` on the script-managed clone (use whatever is on disk) |

### Build system & flags

| Flag | Default | Description |
|---|---|---|
| `--build-system=BS` (`--cmake`, `--autotools`) | `cmake` | Build MOAB with CMake or (deprecated) autotools; the TPL stack is the same either way |
| `--jobs=N` | nprocs | Parallel make jobs |
| `--shared` | off | Build shared libs |
| `--no-static` | off | Disable static (implies `--shared`) |
| `--no-debug` | off | Disable debug symbols |
| `--no-optimize` | off | Disable compiler optimization |
| `--extra=ARGS` | empty | Additional args appended verbatim to MOAB's configure or `cmake` invocation |
| `--extra-zoltan=ARGS` | empty | Additional args appended verbatim to **Zoltan's** `configure` invocation (e.g. `LIBS=-lopenblas`, `--with-gnumake`). Changing this between runs auto-triggers a Zoltan rebuild. |
| `--extra-tempestremap=ARGS` | empty | Additional args appended verbatim to **TempestRemap's** `configure` invocation. Use this for site-specific BLAS/LAPACK selection — e.g. `--extra-tempestremap="--with-blas=-L/opt/mkl/lib -lmkl_rt --with-lapack=-L/opt/mkl/lib"` or `--extra-tempestremap="LIBS=-lessl -lxlf90_r"`. Changing this between runs auto-triggers a TempestRemap rebuild. |

### TPL provider paths

| Flag | Description |
|---|---|
| `--mpi-root=PATH` | MPI install root. If set, `$MPI_ROOT/bin/mpi*` is preferred, and `--with-mpi=$MPI_ROOT` is passed to MOAB. Ignored (with a warning) under `--serial-build`. |
| `--<tpl>-root=PATH` | Pre-installed root for `eigen`, `hdf5`, `netcdf`, `pnetcdf`, `metis`, `parmetis`, `zoltan`, `tempestremap` (or the env vars in [Third-party libraries](#third-party-libraries-tpls)). Without one, the profile's default TPLs are built on demand (standalone: hdf5, metis, eigen3; e3sm: eigen3, pnetcdf, zoltan, tempestremap) and the rest are off. |
| `--download-<tpl>` / `--without-<tpl>` / `--with-<tpl>=PATH\|download\|no` | Build on demand / disable / either. `--download-all`, `--with-e3sm-tpls`, `--without-e3sm-tpls` and `--without-default-tpls` change the defaults. |
| `--blaslapack-root=PATH` | BLAS/LAPACK install root for TempestRemap (or via `BLASLAPACK_ROOT`). Tries `PATH`, `PATH/lib`, `PATH/lib64`, `PATH/lib/intel64`, `PATH/lib/intel64_lin` for `libblas.a`/`liblapack.a` (or MKL / Cray-libsci equivalents). Use when the compiler doesn't supply BLAS/LAPACK automatically. Ignored if `--extra-tempestremap` already sets `--with-blas`/`--with-lapack`. |
| `--cppflags=ARGS` | Extra `CPPFLAGS` appended to TempestRemap's configure (or via `TEMPESTREMAP_CPPFLAGS`), e.g. `-I` paths for a nonstandard BLAS/LAPACK header location. |
| `--cxxflags=ARGS` | Extra `CXXFLAGS` appended to TempestRemap's configure (or via `TEMPESTREMAP_CXXFLAGS`). |

### Compiler overrides

| Flag | Description |
|---|---|
| `--cc=BIN` | Explicit C compiler (binding — overrides MPI auto-detection) |
| `--cxx=BIN` | Explicit C++ compiler |
| `--fc=BIN` | Explicit Fortran compiler |
| `--f77=BIN` | Explicit F77 compiler |

### Machine selection

| Flag | Default | Description |
|---|---|---|
| `--machine=NAME` | `auto` | Use the named entry from the machine database (`bebop`, `improv`, `crux`, `gce`, `perlmutter`, `pmgpu`). `auto` runs `detect_machine` against `LMOD_SYSTEM_NAME`/`NERSC_HOST`/hostname and silently falls through if no entry matches. **Any E3SM CIME machine works too:** under `--profile=e3sm` with `--e3sm-root` set, `NAME` can be any `MACH=` from `config_machines.xml` (frontier, anvil, chrysalis, polaris, aurora, …) — install-moab.sh synthesizes a minimal entry on the fly. Run `--list-machines --e3sm-root=PATH` to see the full set. **Shortcut:** `--machine=NAME:COMPILER` (e.g. `--machine=anvil:intel`) is equivalent to `--machine=NAME --compiler=COMPILER`. |
| `--compiler=NAME` | entry's `default_compiler` | Compiler family on the chosen machine: `gnu`, `intel`, `cray`, `nvhpc`, `nvidia`, `aocc`. Warning (not error) if not in the entry's `supported_compilers`. With `--profile=e3sm`, this keys the `<modules compiler="X">` and `<environment_variables compiler="X">` filters in `config_machines.xml`. An explicit `--compiler=` overrides the inline `:COMPILER` from `--machine=NAME:COMPILER`. |
| `--list-machines` | — | Print the registry (with auto-detected entry marked) and exit. Requires no env vars; safe to run on a login node before any modules are loaded. |

### Profile + E3SM env

| Flag | Default | Description |
|---|---|---|
| `--profile=NAME` | `standalone` | `standalone` (trust user env, default) or `e3sm` (load env from CIME). |
| `--e3sm-root=PATH` | `$E3SM_ROOT` env | Path to E3SM checkout. Optional for `--profile=e3sm` when the `query_machine_env` tier is usable (it self-bootstraps); required only if that tier falls back to `e3sm_env.py`. When given, must contain `cime_config/machines/config_machines.xml`. |
| `--yes`, `-y` | — | Bypass the e3sm-profile env-confirmation prompt. Required when stdin is not a tty (CI). Equivalent to `ASSUME_YES=yes`. |
| `--print` | — | Emit only the resolved MOAB configure/cmake command (copy-pasteable). Implies `--dry-run`. |
| `--verbose`, `-v` | off | Show the full informational firehose: orchestration banner, per-file verification details, per-line TPL build log tail. Default is quiet — only phase milestones, success markers, warnings, and errors. |

### Resume / cleanup controls

| Flag | Default | Description |
|---|---|---|
| `--clean` | off | Wipe `BUILD_DIR` before doing anything (full restart) |
| `--clean-tpls` | off | Wipe `TPL_PREFIX` and force TPL rebuilds |
| `--no-reuse-tpls` | off | Always rebuild TPLs even if install marker exists |
| `--reconfigure` | off | Force MOAB re-configure even if build dir is already configured and fingerprint matches |

### Behavior toggles

| Flag | Default | Description |
|---|---|---|
| `--check` | off | Run `make check` (autotools) or `ctest` (CMake) after build |
| `--skip-mpi-validation` | off | Skip the MPI compile-and-link sanity test (only if you can't compile on the host, e.g. a login node with no compiler license) |
| `--serial-build` | off | Build without MPI using plain (non-MPI) compilers: `MPI_ROOT` is ignored (with a warning), PnetCDF/ParMETIS/Zoltan are skipped (with a warning if requested), and MPI validation is skipped. HDF5/NetCDF-C, given or built, are serial builds. |
| `--no-tail` | off | Suppress live tail of TPL build logs |
| `--dry-run` | off | Print all planned commands and resume state, but do not execute |
| `-h`, `--help` | — | Show help and exit |

---

## All environment variables

Every flag has an env-var equivalent. Env vars are read once at startup; CLI
flags override them.

| Env var | Equivalent flag | Notes |
|---|---|---|
| `PREFIX_PATH` | `--prefix` | |
| `TPL_PREFIX` | `--tpl-prefix` | |
| `BUILD_DIR` | `--build-dir` | |
| `MOAB_SRC_DIR` | `--src-dir` | Setting this in env is treated as "user-managed" — no git ops. |
| `MOAB_REPO_URL` | `--moab-repo` | |
| `MOAB_BRANCH` | `--moab-branch` | |
| `NO_SOURCE_UPDATE` | `--no-source-update` | `yes`/`no` |
| `BUILD_SYSTEM` | `--build-system`, `--cmake`, `--autotools` | `cmake` (default) / `autotools` |
| `JOBS` | `--jobs` | |
| `MPI_ROOT` | `--mpi-root` | Empty value (e.g. `--mpi-root=$MPI_ROOT` where the var is unset) is detected, warned about, and treated as unset. Ignored (with a warning) under `--serial-build`. |
| `EIGEN_{PATH,DIR,ROOT}`, `EIGEN3_{PATH,DIR,ROOT}` | `--eigen-root` | Path, `download`, or `no`. `*_PATH` > `*_DIR` > `*_ROOT` for every TPL. |
| `HDF5_{PATH,DIR,ROOT}` | `--hdf5-root` | Path, `download`, or `no`. A path must be a parallel build (serial under `--serial-build`). |
| `NETCDF_{PATH,DIR,ROOT}`, `NETCDF_C_{PATH,DIR,ROOT}`, `NETCDFROOT` | `--netcdf-root` | Path, `download`, or `no`. A path needs an HDF5 root too (given or derivable from its `nc-config`) and must support NetCDF-4 + parallel I/O (serial under `--serial-build`). |
| `PNETCDF_{PATH,DIR,ROOT}` | `--pnetcdf-root` | Path, `download`, or `no`. Ignored under `--serial-build`. |
| `METIS_*`, `PARMETIS_*`, `ZOLTAN_*`, `TEMPESTREMAP_*` (`_PATH`, `_DIR`, `_ROOT`) | `--<tpl>-root` | Path, `download`, or `no`. ParMETIS/Zoltan are ignored under `--serial-build`. |
| `DOWNLOAD_ALL` | `--download-all` | `yes`/`no` |
| `WITH_E3SM_TPLS` | `--with-e3sm-tpls`, `--without-e3sm-tpls` | `yes`/`no`; unset = the profile decides |
| `WITH_DEFAULT_TPLS` | `--without-default-tpls` | `yes`/`no`, default `yes` |
| `TPL_ARCHIVES_DIR` | `--tpl-archives-dir` | |
| `EXTRA_{HDF5,NETCDF,PNETCDF,METIS,PARMETIS}_ARGS` | `--extra-<tpl>` | |
| `SERIAL_BUILD` | `--serial-build` | `yes`/`no`, default `no`. |
| `BLASLAPACK_ROOT` | `--blaslapack-root` | Optional. BLAS/LAPACK root for TempestRemap. |
| `TEMPESTREMAP_CPPFLAGS` | `--cppflags` | Optional. Extra CPPFLAGS for TempestRemap's configure. |
| `TEMPESTREMAP_CXXFLAGS` | `--cxxflags` | Optional. Extra CXXFLAGS for TempestRemap's configure. |
| `CC`, `CXX`, `FC`, `F77` | `--cc/--cxx/--fc/--f77` | **Env-set values are HINTS only** — overridden by MPI wrappers from MPI_ROOT or PATH. Use `--cc=…` for a binding override. |
| `ENABLE_DEBUG` | `--no-debug` | `yes`/`no`, default `yes` |
| `ENABLE_OPTIMIZE` | `--no-optimize` | `yes`/`no`, default `yes` |
| `ENABLE_SHARED` | `--shared` | `yes`/`no`, default `no` |
| `ENABLE_STATIC` | `--no-static` | `yes`/`no`, default `yes` |
| `RUN_CHECK` | `--check` | |
| `CLEAN_BUILD` | `--clean` | |
| `CLEAN_TPLS` | `--clean-tpls` | |
| `REUSE_TPLS` | `--no-reuse-tpls` (negation) | default `yes` |
| `RECONFIGURE` | `--reconfigure` | |
| `SKIP_MPI_VALIDATION` | `--skip-mpi-validation` | |
| `TAIL_LOGS` | `--no-tail` (negation) | default `yes` |
| `DRY_RUN` | `--dry-run` | |
| `EXTRA_MOAB_ARGS` | `--extra` | |
| `EXTRA_ZOLTAN_ARGS` | `--extra-zoltan` | Verbatim extras for Zoltan configure. Stamped at `$TPL_PREFIX/zoltan/.install-moab.extra_args` for change detection. |
| `EXTRA_TEMPESTREMAP_ARGS` | `--extra-tempestremap` | Verbatim extras for TempestRemap configure. Stamped at `$TPL_PREFIX/tempestremap/.install-moab.extra_args`. |
| `DOWNLOAD_RETRIES` | — | Tarball download retry count, default 5 |
| `DOWNLOAD_RETRY_DELAY` | — | Seconds between download retries, default 10 |
| `TPL_MAX_ATTEMPTS` | — | Per-TPL configure/build/install retry budget, default 3 |
| `TPL_MIRROR` | — | Override default ANL TPL mirror |

---

## Compiler resolution rules

The script resolves each of `CC`, `CXX`, `FC`, `F77` independently using
the following priority:

1. **`--cc/--cxx/--fc/--f77` flag** — binding. If you pass an explicit flag,
   that compiler is used as-is, regardless of MPI auto-detection.
2. **`$MPI_ROOT/bin/<wrapper>`** — if `MPI_ROOT` is set and the canonical
   wrapper exists.
3. **`$MPI_ROOT/bin/<alternate>`** — alternates per language:
   - C: (none)
   - C++: `mpic++`, `mpiCC`, `CC`
   - F90/F77: `mpifort`, `mpiifort`, `ftn`
4. **PATH lookup of the canonical wrapper** (`mpicc/mpicxx/mpif90/mpif77`).
   This **overrides env-set non-MPI compilers**, with a log message
   explaining the override.
5. **PATH lookup of alternates**.
6. **Env-set `CC`/`CXX`/`FC`/`F77` value** — last resort, will likely fail
   the MPI compile test.
7. Hard error listing everything tried.

**Why env-set CC is demoted:** on Spack-managed systems, `module load gcc-12`
sets `CC=/path/to/gcc`, which is not an MPI wrapper. Treating env CC as a
binding override caused MPI auto-detection to be silently bypassed. Now,
env CC is a hint that the script may override when an MPI wrapper is
available; pass `--cc=…` if you really need a binding override.

### Cray exception

When the script detects a Cray PrgEnv environment **and** `MPI_ROOT` is not
set, the search order is reordered so that the canonical wrappers are
`cc/CC/ftn` and `mpicc/mpicxx/mpif90` are tried only as alternates. See
[Cray PrgEnv detection](#cray-prgenv-detection).

### F77 fallback

If no `mpif77`/`mpifort`/`mpiifort`/`ftn` is found, the script silently
reuses `FC` as `F77` (with a warning). Modern systems often don't ship a
distinct F77 compiler.

### Empty `MPI_ROOT`

If you invoke `--mpi-root=$MPI_ROOT` and your shell expands that to empty
(because `MPI_ROOT` isn't set in your env), the script emits:

```
WARNING: MPI_ROOT is set but empty (did you forget to load the MPI module
before invoking the script?). Treating as unset.
```

…and proceeds with PATH/Cray fallback resolution.

---

## MPI wrapper validation

After compiler resolution and **before any TPL or MOAB work**, each resolved
wrapper is exercised with a tiny MPI compile-and-link test:

- **C**: `mpi.h` + `MPI_Init` + `MPI_Comm_rank` + `MPI_Finalize`
- **C++**: same, with `<iostream>`
- **Fortran**: fixed-form, `include 'mpif.h'` + `MPI_Init/Finalize`

If any test fails, the script aborts with the actual compiler output
printed inline (not buried in a log file you have to find).

Why this matters: a misnamed wrapper, missing module, broken PrgEnv, or
unresolved `mpi.h` would otherwise only fail much later inside a TPL's
configure or MOAB's link step — wasting hours.

To bypass (e.g., login node with no compute license), pass
`--skip-mpi-validation`. The build will proceed and likely fail later in
the same way, but you'll have an explicit warning.

---

## MOAB source management

### Two modes

#### Script-managed (default)

If `--src-dir` is **not** set, the script owns the MOAB checkout at
`$BUILD_DIR/moab-src`:

- **First run**: `git clone --depth 1 --branch main --single-branch
  https://github.com/sigma-toolkit/MOAB.git $BUILD_DIR/moab-src`
- **Subsequent runs**: re-point `origin` at `--moab-repo` (so pre-GitHub
  Bitbucket clones migrate automatically), `git fetch --depth 1 origin main`,
  then `git checkout --detach FETCH_HEAD` (forced fast-forward to upstream)
- After clone/update, if `configure` is missing, runs `autoreconf -fi`
  to generate it.

To opt out of the update (e.g., to pin a specific commit you've already
checked out manually): `--no-source-update`.

To use a custom remote or branch: `--moab-repo=URL --moab-branch=NAME`.

#### User-managed (when `--src-dir=PATH` is set)

The directory at `PATH` is used as-is. **Zero git operations are performed.**
This is the right mode for:

- Development checkouts on a feature branch with uncommitted changes
- Pre-fetched tarball extractions (non-git source trees)
- Pinned commits the user has already checked out

`autoreconf -fi` is still run if `configure` is missing.

### Refusal cases

If `$BUILD_DIR/moab-src` exists but isn't a `.git` directory and isn't
empty, the script refuses to proceed — won't nuke a directory it doesn't
own. Either remove it manually or use `--src-dir=PATH` to point elsewhere.

### Source HEAD in the configure fingerprint

The MOAB source HEAD's git hash is included in the configure fingerprint
(see [Resume behavior](#resume-behavior)), so a fresh `git pull` that
moves HEAD automatically forces a MOAB re-configure on the next run, even
if no flags changed.

---

## TPL build pipeline

Three TPLs are managed entirely by the orchestrator. MOAB's own
`--download-*` macros are **not** used.

### Eigen3 (3.4.0)

- **Source**: tarball from `$TPL_MIRROR/eigen-3_4_0.tar.gz`, with GitLab
  fallback at `https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz`
- **Build**: header-only — extract and copy `Eigen/`, `unsupported/` to
  `$TPL_PREFIX/eigen3/include/eigen3/`
- **Install marker**: `$TPL_PREFIX/eigen3/include/eigen3/Eigen/Dense`

### Zoltan (3.9.1)

- **Source**: tarball from `$TPL_MIRROR/zoltan-3_9_1.tar.gz`, with GitHub
  fallback at `https://github.com/sandialabs/Zoltan/archive/refs/tags/v3.901.tar.gz`
- **Build**: autotools out-of-tree:
  ```
  configure --prefix=$TPL_PREFIX/zoltan --libdir=$TPL_PREFIX/zoltan/lib \
            --with-pic=1 --enable-mpi \
            --enable-shared=$ENABLE_SHARED --enable-static=$ENABLE_STATIC \
            CC=$CC CXX=$CXX FC=$FC F77=$F77
  make -j$JOBS
  make install
  ```
- **Install marker**: `$TPL_PREFIX/zoltan/include/zoltan.h`

### TempestRemap

- **Source** (preferred): `git clone --depth 1 --branch master --single-branch
  https://github.com/E3SM-Project/tempestremap.git`
- **Source fallback** (only if `git` isn't on PATH): tarball download from
  `https://github.com/E3SM-Project/tempestremap/archive/refs/heads/master.tar.gz`
- **Build**: autotools out-of-tree:
  ```
  configure --prefix=$TPL_PREFIX/tempestremap \
            --libdir=$TPL_PREFIX/tempestremap/lib \
            --with-pic=1 --enable-shared=$ENABLE_SHARED --enable-static=$ENABLE_STATIC \
            --with-netcdf=$NETCDF_C_PATH --with-hdf5=$HDF5_ROOT \
            CC=$CC CXX=$CXX FC=$FC F77=$F77
  make -j$JOBS
  make install
  ```
- **Install marker**: `$TPL_PREFIX/tempestremap/include/TempestRemapAPI.h`

### Common TPL behaviors

- **Source preparation sentinel**: `$srcdir/.install-moab.source_ok` written
  only after a verified clone or extract. Partial extractions are detected
  and re-done.
- **Per-TPL retry loop**: each TPL gets up to `TPL_MAX_ATTEMPTS` (default 3)
  configure/build/install cycles. After each failure, the per-phase log is
  scanned for known patterns and a targeted remediation is applied (see
  [Failure remediation](#failure-remediation)).
- **Build dir wiped on retry** to avoid contamination from a previous
  failed attempt.
- **Reuse on subsequent runs**: by default (`REUSE_TPLS=yes`), if a TPL's
  install marker exists, the entire build/install phase is skipped. Force a
  rebuild with `--no-reuse-tpls`, or wipe with `--clean-tpls`.

---

## Build-system selection

### `--build-system=cmake` (default)

```
cmake -S $MOAB_SRC_DIR -B $BUILD_DIR/moab \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DCMAKE_INSTALL_PREFIX=$PREFIX_PATH \
    -DBUILD_SHARED_LIBS=OFF \
    -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX -DCMAKE_Fortran_COMPILER=$FC \
    -DENABLE_MPI=ON -DMPI_HOME=$MPI_ROOT \
    -DENABLE_HDF5=ON -DHDF5_ROOT=$HDF5_ROOT \
    -DENABLE_NETCDF=ON -DNETCDF_DIR=$NETCDF_C_PATH \
    -DENABLE_PNETCDF=ON -DPNETCDF_DIR=$PNETCDF_PATH \
    -DENABLE_EIGEN=ON -DEigen3_DIR=$TPL_PREFIX/eigen3/share/eigen3/cmake \
    -DENABLE_ZOLTAN=ON -DZOLTAN_DIR=$TPL_PREFIX/zoltan \
    -DENABLE_TEMPESTREMAP=ON -DTEMPESTREMAP_DIR=$TPL_PREFIX/tempestremap

cmake --build $BUILD_DIR/moab --parallel $JOBS
[ctest --output-on-failure -j$JOBS]
cmake --install $BUILD_DIR/moab
```

### `--build-system=autotools` (deprecated)

The autotools build is deprecated as of MOAB 5.7.0 and will be removed in the
next release.

```
$MOAB_SRC_DIR/configure \
    --with-mpi=$MPI_ROOT                 # or bare --with-mpi if MPI_ROOT unset
    CC=$CC CXX=$CXX FC=$FC F77=$F77 \
    --with-hdf5=$HDF5_ROOT \
    --with-netcdf=$NETCDF_C_PATH \
    --with-pnetcdf=$PNETCDF_PATH \
    --with-eigen3=$TPL_PREFIX/eigen3/include/eigen3 \
    --with-zoltan=$TPL_PREFIX/zoltan \
    --with-tempestremap=$TPL_PREFIX/tempestremap \
    --enable-optimize --enable-debug \
    --disable-shared --enable-static \
    --prefix=$PREFIX_PATH

make -j$JOBS
[make -j$JOBS check]
make install
```

`CMAKE_BUILD_TYPE` is derived from `ENABLE_DEBUG`/`ENABLE_OPTIMIZE`:

| `ENABLE_DEBUG` | `ENABLE_OPTIMIZE` | `CMAKE_BUILD_TYPE` |
|:-:|:-:|:--|
| yes | yes | RelWithDebInfo |
| yes | no | Debug |
| no | yes | Release |

---

## Resume behavior

**Re-running the script with the same flags is a no-op for already-completed
work.** Four levels of granularity:

1. **TPL install markers** — if `$TPL_PREFIX/<tpl>/<known-header>` exists,
   the entire TPL build is skipped.
2. **TPL extraction sentinel** — `$srcdir/.install-moab.source_ok` written
   only after a verified extract; partial extractions get re-done on retry.
3. **MOAB configured?** — checked by presence of `Makefile` + `config.status`
   (autotools) or `CMakeCache.txt` (cmake).
4. **MOAB args fingerprint** — `sha256(<build-system>|src=<git-HEAD>|<args…>)`,
   stored at `$MOAB_BUILD_DIR/.install-moab.config_fingerprint`. Compared on
   each run; if it differs, MOAB is automatically re-configured.

The fingerprint includes the MOAB source git HEAD, so a `git pull` that
advances HEAD forces a re-configure even without any flag changes.

After re-configure is skipped, `make` (autotools) or `cmake --build` (CMake)
runs and **incrementally rebuilds only the changed translation units**.
Then `make install` / `cmake --install` runs.

### State banner

Before doing any work, the script prints a state report:

```
========== Resume state ==========

[install-moab]   eigen3:       installed at /home/me/install/MOAB/tpls/eigen3 -- WILL SKIP
[install-moab]   zoltan:       installed at /home/me/install/MOAB/tpls/zoltan -- WILL SKIP
[install-moab]   tempestremap: not installed -- WILL BUILD
[install-moab]   moab:         configured (fingerprint match) -- WILL SKIP CONFIGURE, resume make/install
```

### Forcing a re-do

| What you want | Flag |
|---|---|
| Force MOAB re-configure (TPLs unchanged) | `--reconfigure` |
| Force one TPL rebuild | Delete its install marker, e.g. `rm $TPL_PREFIX/zoltan/include/zoltan.h` |
| Force all TPL rebuilds | `--no-reuse-tpls` |
| Wipe TPL installs | `--clean-tpls` |
| Wipe everything in `BUILD_DIR` and start over | `--clean` |
| Skip the git pull on script-managed clone | `--no-source-update` |

---

## Failure remediation

When a TPL phase fails, the per-phase log (`$BUILD_DIR/tpl-logs/<phase>_<tpl>.log`)
is scanned for known failure fingerprints and the script applies a targeted
remediation, then retries.

| Pattern detected (regex on log) | Remediation | Common cause |
|---|---|---|
| `Could not resolve host` / `Connection (timed out\|refused)` / `Network is unreachable` | Delete cached archive, re-download | Transient network |
| `multiple definition of` / `undefined reference to Zoltan_*` / `relocation R_X86_64...` | Add `CFLAGS=-fcommon` and rebuild | GCC ≥10 default `-fno-common` breaks Zoltan 3.9.1 |
| `aclocal not found` / `cannot find install-sh` | Run `autoreconf -fi` in the TPL src dir | Fresh git clone missing autotools-generated files |
| `netcdf.h: No such file` / `Cannot find NetCDF` | Export `NETCDFROOT/NETCDF_DIR/NETCDF_PATH` for TempestRemap | TempestRemap doesn't see `--with-netcdf` because of bad pkg-config or env |
| C++14 errors (`requires C++14`, `range-based for loops are not allowed`) | Force `CXXFLAGS=-std=c++14` | Old default C++ standard on the system compiler |
| `cannot find -llapack` / undefined `dgemm_` / `dsyev_` | Append `-llapack -lblas` to `LDFLAGS` | TempestRemap needs LAPACK on systems without auto-detection |
| `Permission denied` / `Read-only file system` / `No space left` | Reported as unrecoverable; no retry | Filesystem problem — user must fix |

The retry budget is `TPL_MAX_ATTEMPTS` (default 3). After exhaustion, the
script aborts with the path to the per-phase log files.

If no known pattern matches a failure, the script aborts immediately
rather than retrying blindly.

---

## Cray PrgEnv detection

The script detects a Cray Programming Environment when **any** of these is
true:

- `PE_ENV` is set (set by `module load PrgEnv-{gnu,cray,intel,aocc,nvhpc}`)
- `CRAYPE_VERSION` is set (set by `craype` itself)
- `/opt/cray` exists

When detected **and** `MPI_ROOT` is not set, the compiler resolver swaps
the search order:

| | Default search order | Cray search order |
|---|---|---|
| C | `mpicc` → `cc` | `cc` → `mpicc` |
| C++ | `mpicxx` → `mpic++ mpiCC CC` | `CC` → `mpicxx mpic++ mpiCC` |
| Fortran | `mpif90` → `mpifort mpiifort ftn` | `ftn` → `mpif90 mpifort mpiifort` |
| F77 | `mpif77` → `mpifort mpiifort ftn` | `ftn` → `mpif77 mpifort mpiifort` |

The user is informed:
```
[install-moab] Cray PrgEnv detected (PE_ENV=GNU CRAYPE_VERSION=2.7.30); preferring cc/CC/ftn wrappers
```

If the user **does** pass `--mpi-root` on a Cray, that's interpreted as
"I'm using a non-craype MPI" and the standard order is used.

---

## Dry-run mode

`--dry-run` prints everything that would happen and exits without doing
work — useful for sanity-checking a new machine.

What `--dry-run` shows:

- The full orchestration banner (resolved compilers, paths, knobs)
- The MPI validation step is **skipped** (so dry-run works without an MPI
  install)
- The Resume state report
- Per-TPL recipes (source URL or git repo, install location)
- The exact MOAB invocation (`configure …` or `cmake …`) with all args

Example (truncated):

```
$ ./install-moab.sh --dry-run --hdf5-root=/opt/hdf5 --netcdf-root=/opt/netcdf --pnetcdf-root=/opt/pnetcdf

========== MOAB orchestration ==========

[install-moab] MOAB source dir : /home/me/moab-build/moab-src (script-managed: https://github.com/sigma-toolkit/MOAB.git @ main)
[install-moab] Build dir       : /home/me/moab-build
[install-moab] MOAB install    : /home/me/install/MOAB
[install-moab] TPL install     : /home/me/install/MOAB/tpls
[install-moab] Build system    : cmake
[install-moab] Compilers       : CC=/opt/mpich/bin/mpicc CXX=/opt/mpich/bin/mpicxx FC=/opt/mpich/bin/mpif90 F77=/opt/mpich/bin/mpif77

========== Resume state ==========

[install-moab]   eigen3:       not installed -- WILL BUILD
[install-moab]   zoltan:       not installed -- WILL BUILD
[install-moab]   tempestremap: not installed -- WILL BUILD
[install-moab]   moab:         not configured -- WILL CONFIGURE

[install-moab] Per-TPL recipes (would run, in order):
[install-moab]   eigen3:       https://web.cels.anl.gov/.../eigen-3_4_0.tar.gz -> .../tpls/eigen3
[install-moab]   zoltan:       https://web.cels.anl.gov/.../zoltan-3_9_1.tar.gz -> .../tpls/zoltan
[install-moab]   tempestremap: git --depth 1 https://github.com/E3SM-Project/tempestremap.git@master -> .../tpls/tempestremap

[install-moab] MOAB invocation (cmake):
  cmake -S /home/me/moab-build/moab-src -B /home/me/moab-build/moab \
      -DCMAKE_BUILD_TYPE=RelWithDebInfo \
      -DCMAKE_C_COMPILER=/opt/mpich/bin/mpicc \
      [...]
```

---

## Verification

After install, the script checks for known artifacts:

- `$PREFIX_PATH/include/moab/Core.hpp`
- `$PREFIX_PATH/lib/libMOAB.{a,so,dylib}` (any one suffices)
- `$TPL_PREFIX/eigen3/include/eigen3/Eigen/Dense`
- `$TPL_PREFIX/zoltan/include/zoltan.h`
- `$TPL_PREFIX/zoltan/lib/libzoltan.{a,so,dylib}`
- `$TPL_PREFIX/tempestremap/include/TempestRemapAPI.h`
- `$TPL_PREFIX/tempestremap/lib/libTempestRemap.{a,so,dylib}`

Each missing artifact is logged as a warning. The script does not abort on
verification failure (the install completed; just inform the user).

The final message lists environment variables to add to your downstream
shell:

```
[install-moab] MOAB installed at: /home/me/install/MOAB
[install-moab] TPLs installed under: /home/me/install/MOAB/tpls
[install-moab] Add the following to your environment for downstream use:
[install-moab]   export MOAB_ROOT=/home/me/install/MOAB
[install-moab]   export PATH=$MOAB_ROOT/bin:$PATH
[install-moab]   export PKG_CONFIG_PATH=$MOAB_ROOT/lib/pkgconfig:$PKG_CONFIG_PATH
[install-moab]   export ZOLTAN_DIR=/home/me/install/MOAB/tpls/zoltan
[install-moab]   export TEMPESTREMAP_DIR=/home/me/install/MOAB/tpls/tempestremap
[install-moab]   export EIGEN3_DIR=/home/me/install/MOAB/tpls/eigen3/include/eigen3
```

---

## Logging and live progress

Each TPL phase writes its full output to a log file:

```
$BUILD_DIR/tpl-logs/config_<tpl>.log
$BUILD_DIR/tpl-logs/build_<tpl>.log
$BUILD_DIR/tpl-logs/install_<tpl>.log
```

By default (`TAIL_LOGS=yes`), while a phase is running the script tails the
log file in the background and prefixes each line with the log name:

```
  [eigen3-install] copying ...
  [zoltan-config]  checking for gcc... /opt/mpich/bin/mpicc
  [zoltan-build]   make[1]: Entering directory '...'
```

Disable with `--no-tail` if the live output is noisy.

MOAB's own configure output goes to `$MOAB_BUILD_DIR/config.log` (autotools)
or to stdout/stderr (CMake). On configure failure, the last 60 lines of
`config.log` are printed automatically.

---

## Exit codes

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | usage / argument error (bad flag, missing src dir when `--src-dir` used, etc.) |
| 2 | environment / dependency missing (no `git`, no `cmake`, missing required env var, MPI validation failed, compiler not found) |
| 3 | configure / build / install / clone failure |

---

## Common workflows

### First-time install on a new machine

```bash
# Inspect what would happen first
./install-moab.sh --dry-run \
    --hdf5-root=$HDF5_ROOT --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH

# Run for real
./install-moab.sh \
    --hdf5-root=$HDF5_ROOT --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH \
    --prefix=$HOME/install/MOAB --jobs=16
```

### Update MOAB to latest main

Same command. The script:
1. Shallow fetch of `main` + detached checkout
2. Skips TPLs (markers exist)
3. Reconfigures MOAB (HEAD changed → fingerprint differs)
4. `make` rebuilds only changed files
5. `make install`

### Pin MOAB to a specific commit

```bash
# Option 1: track a different branch
./install-moab.sh --moab-branch=release-v5.6.0 ...

# Option 2: check out manually and use --src-dir
git clone https://github.com/sigma-toolkit/MOAB.git /scratch/me/moab-src
cd /scratch/me/moab-src && git checkout 91b54bd8e
./install-moab.sh --src-dir=/scratch/me/moab-src ...
```

### Develop on a feature branch

```bash
# Use --src-dir to keep your branch and uncommitted changes safe
./install-moab.sh --src-dir=/path/to/my/checkout ...
# After editing source: just re-run -- make builds incrementally
./install-moab.sh --src-dir=/path/to/my/checkout ...
```

### Rebuild MOAB only (TPLs already done)

```bash
# Just re-run; TPLs are skipped automatically
./install-moab.sh ...

# Force MOAB re-configure (e.g., after editing configure.ac)
./install-moab.sh --reconfigure ...
```

### Switch between CMake and autotools

CMake is the default. To build with the deprecated autotools workflow instead:

```bash
./install-moab.sh --build-system=autotools \
    --build-dir=$BUILD_DIR-autotools \   # use a separate build dir
    ...
```

(Both build dirs can coexist; TPLs are shared.)

### CI / scripted build

```bash
./install-moab.sh \
    --hdf5-root=$HDF5_ROOT --netcdf-root=$NETCDF_C_PATH --pnetcdf-root=$PNETCDF_PATH \
    --prefix=$WORK/install/MOAB \
    --build-dir=$WORK/build/moab \
    --jobs=$(nproc) \
    --check \
    --no-tail \
    || { echo "MOAB build failed; see $WORK/build/moab/tpl-logs/ and $WORK/build/moab/moab/config.log"; exit 1; }
```

---

## Troubleshooting

### `--profile=e3sm` errors

**`--e3sm-root=PATH is not an E3SM checkout`**
The path must contain `cime_config/machines/config_machines.xml` — i.e.,
the root of an E3SM checkout, not the CIME submodule.

**`--profile=e3sm with no --e3sm-root=PATH/$E3SM_ROOT requires the query_machine_env tier`**
You omitted `--e3sm-root`/`$E3SM_ROOT`, and the `query_machine_env` tier
(which can self-bootstrap E3SM's config without a local checkout) isn't
usable here — check the warnings just above this error for the actual
cause (no `git`, `python3` < 3.9, no network, or `--skip-query-machine-env`
was passed). Either fix that, or pass `--e3sm-root=PATH` to use the
`e3sm_env.py` fallback instead.

**`machine 'X' has no E3SM config_machines.xml mapping`**
The machine entry in `install-moab.sh` has an empty
`MACHINE_META_E3SM_NAME`. Either fix the entry (look up `MACH=` in
`config_machines.xml`) or use `--profile=standalone`.

**`HDF5_ROOT is not set` after the e3sm env loaded**
config_machines.xml deliberately doesn't export `HDF5_ROOT` for some
machines (bebop, improv, pm-cpu, crux). When the `scripts/e3sm_env.py`
fallback tier runs, its output prints a `# NOTE` explaining this (the
`query_machine_env` tier may not). Pass `--hdf5-root=PATH` explicitly.
For Cray PrgEnv, the `e3sm_env.py` fallback also auto-aliases
`$CRAY_HDF5_PARALLEL_PREFIX` → `HDF5_ROOT` after sourcing.

**`<tool> exited non-zero`**
Either tier can fail this way — the log line names which one ran, e.g.
`query_machine_env exited non-zero` or `e3sm_env.py exited non-zero`
(see [E3SM env resolution](#e3sm-env-resolution) for the tier order).
Check `$BUILD_DIR/.../e3sm_env.*.sh` (the temp file path is logged). Most
common cause: machine name not recognized by the tool that ran. Verify
with `grep MACH= $E3SM_ROOT/cime_config/machines/config_machines.xml`,
or pass `--skip-query-machine-env` to force the `e3sm_env.py` fallback
and narrow down which tier is at fault.

**Tier 1 (CIME API) failed; falling back to direct XML parse**
Cosmetic warning. The direct XML parse handles all current schema features
correctly; verified byte-identical output for bebop. The only practical
difference is that CIME's API would catch some schema evolution
automatically, while the fallback may need an update if CIME ever
changes the `config_machines.xml` schema significantly.

**Modules fail to load when sourcing the e3sm env**
The emitted snippet runs `module load` for each module in
config_machines.xml. If one is unavailable on the target machine, check:
- That you're on the right machine (the entry in `config_machines.xml`
  may name modules that only exist on that specific cluster)
- That your shell has `module` available (the snippet sources Lmod's
  init script first; if that init script doesn't exist, the warning is
  printed but bash continues — the next `module load` will fail)
- That E3SM's master is the version you expect; module names get bumped
  over time

**Want to skip the e3sm env loading just this once?**
Pass `--profile=standalone` and load modules yourself. The machine entry's
`standalone_hint` printed in the orchestration banner shows what to load.

### "MPI_ROOT is set but empty" warning

You ran `--mpi-root=$MPI_ROOT` but `$MPI_ROOT` isn't set in your shell. The
script falls back to PATH-based MPI wrappers. If that's not what you want,
either:
- Load the module that sets `MPI_ROOT`
- Or pass an explicit path: `--mpi-root=/opt/mpich`

### MPI validation fails with "mpi.h: No such file or directory"

The compiler resolved is not an MPI wrapper. Check the `Compilers:` line in
the orchestration banner. Common causes:

1. **No MPI module loaded** — `module load mpich` (or your site's
   equivalent) and re-run.
2. **You explicitly passed `--cc=gcc`** — that's binding; remove it.
3. **`--mpi-root` was empty** — see above.

### "configure script missing"

For autotools mode, MOAB's `configure` is generated by `autoreconf -fi`.
The script runs that automatically — but `autoreconf` must be on PATH.
On Ubuntu: `apt install autoconf automake libtool m4`. On Cray:
`module load autoconf-archive` (or similar).

### Zoltan fails with "multiple definition of"

GCC ≥10 defaults to `-fno-common`, which breaks Zoltan 3.9.1. The script
detects this and adds `CFLAGS=-fcommon` automatically on the next attempt.
If the retry budget is exhausted before the fix lands, manually:

```bash
rm -rf $BUILD_DIR/tpl-work/zoltan
CFLAGS="-fcommon" ./install-moab.sh ... --extra="CFLAGS=-fcommon"
```

### Site-specific BLAS / LAPACK (MKL, OpenBLAS, ESSL, libsci, AOCL, …)

Both TempestRemap and MOAB use **autoconf-archive's `AX_BLAS` / `AX_LAPACK`**
macros, which expose `--with-blas=<libs-string>` and `--with-lapack=<libs-string>`.
The `<libs-string>` is the LIBS spec used to link a tiny test program. The
script's automatic `lapack` remediation only adds `-llapack -lblas`, which
fails on systems where the host BLAS/LAPACK is MKL, ESSL, OpenBLAS at a
non-default path, Cray libsci, AMD AOCL, netlib-lapack at a custom prefix, etc.
Pass the right linker line explicitly with `--extra-tempestremap=` (TempestRemap)
and `--extra=` (MOAB).

**Quoting matters.** Each `--with-blas=...` / `--with-lapack=...` must arrive
as a single argv entry, even when the value contains spaces. Use shell-quoted
inner values inside outer single quotes:

```bash
# Static netlib-lapack at a custom prefix (e.g. Bebop/Improv at ANL)
BLAS_SPEC='/lcrc/group/e3sm/soft/improv/netlib-lapack/3.12.0/gcc-12.3.0/libblas.a -lgfortran'
LAPACK_SPEC='/lcrc/group/e3sm/soft/improv/netlib-lapack/3.12.0/gcc-12.3.0/liblapack.a -lm'
./install-moab.sh \
    --extra-tempestremap="--with-blas=\"$BLAS_SPEC\" --with-lapack=\"$LAPACK_SPEC\"" \
    --extra="--with-blas=\"$BLAS_SPEC\" --with-lapack=\"$LAPACK_SPEC\"" \
    ...

# Intel MKL (sequential)
MKL_SPEC="-L$MKLROOT/lib/intel64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl"
./install-moab.sh \
    --extra-tempestremap="--with-blas=\"$MKL_SPEC\" --with-lapack=\"$MKL_SPEC\"" \
    --extra="--with-blas=\"$MKL_SPEC\" --with-lapack=\"$MKL_SPEC\"" \
    ...

# OpenBLAS at a custom prefix
./install-moab.sh \
    --extra-tempestremap='--with-blas="-L/opt/openblas/lib -lopenblas"' \
    --extra='--with-blas="-L/opt/openblas/lib -lopenblas"' \
    ...

# Cray libsci (PrgEnv: usually no extras — cc/CC/ftn auto-link libsci)
```

The script `eval`s the value of `--extra-*` so embedded shell quoting is
honored. Without inner quotes around a spaced value the words would be split
into broken half-tokens (e.g. `--with-blas=/path/lib.a` and a stray
`-lgfortran`), which is the failure mode you'll see if you forget them.

The script stamps the extras string at `$TPL_PREFIX/<tpl>/.install-moab.extra_args`
on a successful install. On a re-run, if the new `--extra-<tpl>` differs from
the stamp, that TPL is rebuilt automatically (no need to remember
`--no-reuse-tpls`). The Resume-state banner shows `WILL REBUILD` in that case.

### TempestRemap "Cannot find NetCDF"

The script auto-exports `NETCDFROOT/NETCDF_DIR/NETCDF_PATH` on detection.
If retries are exhausted:

```bash
NETCDFROOT=$NETCDF_C_PATH NETCDF_DIR=$NETCDF_C_PATH ./install-moab.sh ...
```

### Re-running picks up no changes after a `git pull`

The fingerprint should detect that. If not, force it:

```bash
./install-moab.sh --reconfigure ...
```

### "$BUILD_DIR/moab-src exists but is not a git clone"

You probably manually extracted MOAB into the script-managed location.
Either:
- Remove that directory: `rm -rf $BUILD_DIR/moab-src` and re-run (script
  will clone fresh)
- Or use `--src-dir=$BUILD_DIR/moab-src` to tell the script "this is
  user-managed, leave git alone"

### Want to test without committing to a long build

Use `--dry-run` to see exactly what would happen. To test just the source
prep without TPLs, you can manually edit the script and add `exit 0` after
the `prepare_moab_source` call.

### Logs

Everything is in `$BUILD_DIR/tpl-logs/` and `$MOAB_BUILD_DIR/config.log`
(or CMake stdout). Each TPL has three log files (`config_*`, `build_*`,
`install_*`).

---

## What this script does NOT do

- Does **not** build MPI, HDF5, NetCDF-C, or Parallel-NetCDF — those must
  be available already.
- Does **not** install any system packages (autotools, cmake, git, etc.) —
  those must be on PATH.
- Does **not** run `mpiexec` to test the binaries (login nodes typically
  can't run MPI). The MPI validation only compiles and links.
- Does **not** modify shell configuration files. The final summary prints
  the env vars you should add to your shell rc file.
- Does **not** push changes anywhere or modify the git remote of any
  existing checkout.

---

## File locations summary

```
/path/to/install-moab.sh         the script
/path/to/INSTALL-MOAB-E3SM.md         this document

# All under $BUILD_DIR (default $PWD/moab-build):
$BUILD_DIR/moab-src/                  MOAB clone (script-managed)
$BUILD_DIR/tpl-archives/              cached tarballs
$BUILD_DIR/tpl-work/<tpl>/{src,build} per-TPL workspaces
$BUILD_DIR/tpl-logs/                  per-phase per-TPL logs
$BUILD_DIR/moab/                      MOAB out-of-tree build dir
    .install-moab.config_fingerprint  resume detection

# All under $PREFIX_PATH:
$PREFIX_PATH/include/                 MOAB headers
$PREFIX_PATH/lib/                     MOAB libraries
$PREFIX_PATH/tpls/<tpl>/              TPL installs
```
