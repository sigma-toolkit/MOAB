# E3SM machine / compiler support matrix

> **GENERATED FILE — do not edit by hand.** Regenerate with
> `install/scripts/gen_machine_matrix.py --e3sm-root=$E3SM_ROOT`; verify with `--check`.

- Source: `cime_config/machines/config_machines.xml`
- E3SM commit: `487ccfe6bf` (2026-12-09)
- XML sha256 (first 12): `110cc63fa908`
- Machines: 60, distinct compiler names: 22

## How to read this

- Use the **CIME names below** with `install-moab.sh --machine=NAME:COMPILER --profile=e3sm` (e.g. `--machine=aurora:intelgpu`). Names like `oneapi-ifx` or `gnu` are **not** valid unless they appear in the machine's row.
- The **first** compiler listed is the default CIME (and install-moab.sh, when `--compiler` is omitted) picks.
- **modules** column: `specific` = a `<modules compiler=...>` block selects this compiler; `generic` = only an unfiltered `<modules>` block exists, so the same modules load for every compiler (compiler differences, if any, come from env vars or the loaded module stack); `none` (⚠) = the machine has no `<modules>` block at all, so nothing is loaded and the entry is unvalidated for MOAB builds.
- **env vars**: `yes` if a compiler-specific `<environment_variables>` block also matches.

## Matrix

| Machine | Compilers (default first) | MPI libs | Supported by |
|---|---|---|---|
| `WSL2` | **`gnu`** ⚠ | `mpich` | thorntonpe at ornl dot gov |
| `alvarez-cpu` | **`intel`**, `gnu`, `nvidia`, `amdclang` | `mpich` | e3sm |
| `alvarez-gpu` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia`, `intelgpu`, `intel` | `mpich` | e3sm |
| `anlgce-ub22` | **`gnu`** | `mpich`, `openmpi` | jayesh at mcs dot anl dot gov |
| `anlworkstation` | **`gnu`** | `mpich`, `openmpi` | jgfouca at sandia dot gov |
| `aurora` | **`intelgpu`**, `intel` | `mpich` | e3sm |
| `bebop` | **`gnu`** | `openmpi` | E3SM |
| `blues` | **`pgigpu`** | `mvapich` | E3SM |
| `boca` | **`intel`** | `openmpi` | jgfouca at sandia dot gov |
| `cades` | **`gnu`**, `intel` | `openmpi` | yinj -at- ornl.gov |
| `cades-baseline` | **`gnu`** | `openmpi`, `openmpi-amanzitpls`, `mpi-serial` | yuanf -at- ornl.gov |
| `cascade` | **`intel`** | `impi`, `mvapich2` | balwinder.singh -at- pnnl.gov |
| `cech` | **`nvidiagpu`** ⚠, `nvidia` ⚠ | `openmpi` | e3sm |
| `chicoma-cpu` | **`gnu`**, `intel`, `nvidia`, `amdclang` | `mpich` | e3sm |
| `chicoma-gpu` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia` | `mpich` | e3sm |
| `chrysalis` | **`intel`**, `intel-classic`, `gnu` | `openmpi`, `impi` | E3SM |
| `compy` | **`intel`**, `pgi` | `impi`, `mvapich2` | bibi.mathew -at- pnnl.gov |
| `constance` | **`intel`**, `pgi`, `nag` | `mvapich2`, `openmpi`, `intelmpi`, `mvapich` | balwinder.singh -at- pnnl.gov |
| `crux` | **`gnu`** | `mpich` | e3sm |
| `dane` | **`intel`** | `openmpi`, `mvapich2` | boutte3 -at- llnl.gov |
| `eddi` | **`gnu`** ⚠ | `openmpi` | rgknox at lbl gov |
| `flight` | **`intel`** | `openmpi` | jgfouca at sandia dot gov |
| `frontier` | **`craygnu-mphipcc`**, `craygnu`, `craycray-mphipcc`, `craycray` | `mpich` | e3sm |
| `fugaku` | **`gnu`**, `fj` | `fujitsu` | E3SM |
| `ghci` | **`gnu`** ⚠, `intel` ⚠, `gnu-cuda` ⚠, `gnu-hip` ⚠ | `openmpi`, `mpich` | lbertag at sandia dot gov |
| `ghost` | **`intel`** | `openmpi` | jgfouca at sandia dot gov |
| `improv` | **`gnu`** | `openmpi` | E3SM |
| `itasca` | **`intel`** ⚠ | `openmpi` | chen1718 at umn dot edu |
| `jlse` | **`intel`**, `intelgpu`, `gnu` | `mpich`, `impi`, `openmpi` | e3sm |
| `lawrencium-lr3` | **`intel`**, `gnu` | `openmpi` | rgknox and glemieux at lbl dot gov |
| `lawrencium-lr6` | **`intel`**, `gnu` | `openmpi` | rgknox and glemieux at lbl dot gov |
| `linux-generic` | **`gnu`** ⚠ | `openmpi`, `mpich` | jayesh at mcs dot anl dot gov |
| `lobata` | **`gnu`** | `openmpi` | glemieux at lbl dot gov |
| `mac` | **`gnu`** ⚠ | `openmpi`, `mpich` | jnjohnson at lbl dot gov |
| `mappy` | **`gnu`** | `openmpi` | jgfouca at sandia dot gov |
| `melvin` | **`gnu`**, `intel` | `openmpi` | jgfouca at sandia dot gov |
| `mesabi` | **`intel`** ⚠ | `openmpi` | chen1718 at umn dot edu |
| `miller` | **`gnu`**, `cray`, `intel` | `mpt` | e3sm |
| `modex` | **`gnu`** | `openmpi`, `mpi-serial` | sserbin@bnl.gov |
| `muller-cpu` | **`intel`**, `gnu`, `nvidia`, `amdclang` | `mpich` | e3sm |
| `muller-gpu` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia`, `intelgpu`, `intel` | `mpich` | e3sm |
| `narwhal` | **`intel`** | `mpich` | e3sm |
| `oic5` | **`gnu`** ⚠ | `mpich`, `openmpi` | dmricciuto |
| `onyx` | **`intel`** | `mpich` | rasm |
| `pm-cpu` | **`intel`**, `gnu`, `nvidia`, `amdclang` | `mpich` | e3sm |
| `pm-gpu` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia`, `intelgpu`, `intel` | `mpich` | e3sm |
| `polaris` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia` | `mpich` | e3sm |
| `sandiatoss3` | **`intel`** | `openmpi` | jgfouca at sandia dot gov |
| `singularity` | **`gnu`** ⚠ | `mpich` | lukasz at uchicago dot edu |
| `snl-blake` | **`intel18`** | `openmpi` | mdeakin at sandia dot gov |
| `sooty` | **`intel`**, `pgi` | `mvapich2` | balwinder.singh -at- pnnl.gov |
| `spock` | **`gnu`**, `cray` | `mpich` | e3sm |
| `sunspot` | **`intel`**, `intelgpu`, `gnu` | `mpich` | e3sm |
| `swing` | **`pgigpu`** | `openmpi` | E3SM |
| `tahoma` | **`intel`** | `impi`, `mvapich2` | balwinder.singh -at- pnnl.gov |
| `tulip` | **`gnu`** | `openmpi` | e3sm |
| `tuo` | **`crayamd`**, `crayamd-mphipcc` | `mpich` | boutte3 -at- llnl.gov |
| `vista-gg` | **`gnu`**, `nvidia` | `openmpi` | e3sm |
| `vista-gh` | **`gnugpu`**, `gnu`, `nvidiagpu`, `nvidia` | `openmpi` | e3sm |
| `warhawk` | **`intel`** | `mpich` | rasm |

⚠ = no `<modules>` block applies to this compiler (see per-machine detail).

## Per-machine detail

### `WSL2`

Windows Subsystem for Linux v2, using Ubuntu distribution

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | — | `--machine=WSL2:gnu` |

### `alvarez-cpu`

Alvarez CPU nodes -- internal test machine at NERSC, very similar to pm-cpu. each node has 2 AMD EPYC 7713 64-Core (Milan) 512GB

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=alvarez-cpu:intel` |
| `gnu` | specific | yes | `--machine=alvarez-cpu:gnu` |
| `nvidia` | specific | yes | `--machine=alvarez-cpu:nvidia` |
| `amdclang` | specific | yes | `--machine=alvarez-cpu:amdclang` |

### `alvarez-gpu`

Alvarez GPU nodes -- internal test machine at NERSC. similar to pm-gpu

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | yes | `--machine=alvarez-gpu:gnugpu` |
| `gnu` | specific | yes | `--machine=alvarez-gpu:gnu` |
| `nvidiagpu` | specific | yes | `--machine=alvarez-gpu:nvidiagpu` |
| `nvidia` | specific | yes | `--machine=alvarez-gpu:nvidia` |
| `intelgpu` | specific | yes | `--machine=alvarez-gpu:intelgpu` |
| `intel` | specific | yes | `--machine=alvarez-gpu:intel` |

### `anlgce-ub22`

ANL CELS General Computing Environment (Linux) workstation (Ubuntu 22.04)

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | generic | yes | `--machine=anlgce-ub22:gnu` |

### `anlworkstation`

Linux workstation for ANL

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | — | `--machine=anlworkstation:gnu` |

### `aurora`

ALCF Aurora, 10624 nodes, 2x52c SPR, 6x2s PVC, 2x512GB DDR5, 2x64GB CPU-HBM, 6x128GB GPU-HBM, Slingshot 11, PBSPro

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intelgpu` (default) | generic | yes | `--machine=aurora:intelgpu` |
| `intel` | generic | yes | `--machine=aurora:intel` |

### `bebop`

ANL-LCRC, 672-nodes Xeon E5-2695v4 Broadwell 36C/2.10GHz, Intel Omni-Path OPA 100G network, PBS Pro

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | generic | — | `--machine=bebop:gnu` |

### `blues`

ANL/LCRC Linux Cluster

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `pgigpu` (default) | specific | — | `--machine=blues:pgigpu` |

### `boca`

SNL clust

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | generic | yes | `--machine=boca:intel` |

### `cades`

OR-CONDO, CADES-CCSI, os is Linux, 16 pes/nodes, batch system is PBS

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=cades:gnu` |
| `intel` | generic | — | `--machine=cades:intel` |

### `cades-baseline`

OCSS, ornl-css, CADES-baseline, os is Linux, 128 pes/node, batch system is slurm

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=cades-baseline:gnu` |

### `cascade`

PNNL Intel KNC cluster, OS is Linux, batch system is SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=cascade:intel` |

### `cech`

cech machine

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `nvidiagpu` (default) | none | — | `--machine=cech:nvidiagpu` |
| `nvidia` | none | — | `--machine=cech:nvidia` |

### `chicoma-cpu`

Chicoma CPU-only nodes at LANL IC. Each node has 2 AMD EPYC 7H12 64-Core (Milan) 512GB

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=chicoma-cpu:gnu` |
| `intel` | specific | — | `--machine=chicoma-cpu:intel` |
| `nvidia` | specific | — | `--machine=chicoma-cpu:nvidia` |
| `amdclang` | specific | — | `--machine=chicoma-cpu:amdclang` |

### `chicoma-gpu`

Chicoma GPU nodes at LANL IC. Each GPU node has single AMD EPYC 7713 64-Core (Milan) (256GB) and 4 nvidia A100'

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | — | `--machine=chicoma-gpu:gnugpu` |
| `gnu` | specific | yes | `--machine=chicoma-gpu:gnu` |
| `nvidiagpu` | specific | — | `--machine=chicoma-gpu:nvidiagpu` |
| `nvidia` | specific | — | `--machine=chicoma-gpu:nvidia` |

### `chrysalis`

ANL LCRC cluster 512-node AMD Epyc 7532 2-sockets 64-cores per node

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=chrysalis:intel` |
| `intel-classic` | specific | yes | `--machine=chrysalis:intel-classic` |
| `gnu` | specific | yes | `--machine=chrysalis:gnu` |

### `compy`

PNL E3SM Intel Xeon Gold 6148(Skylake) nodes, OS is Linux, SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=compy:intel` |
| `pgi` | specific | — | `--machine=compy:pgi` |

### `constance`

PNL Haswell cluster, OS is Linux, batch system is SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=constance:intel` |
| `pgi` | specific | — | `--machine=constance:pgi` |
| `nag` | specific | yes | `--machine=constance:nag` |

### `crux`

ALCF Cray 256 nodes, AMD EPYC Rome 7742 2-socket 64c CPU, 256GB DDR4

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | generic | — | `--machine=crux:gnu` |

### `dane`

LLNL Linux Cluster, 112 pes/node, batch system is Slurm

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=dane:intel` |

### `eddi`

small developer workhorse at lbl climate sciences

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | yes | `--machine=eddi:gnu` |

### `flight`

SNL clust

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=flight:intel` |

### `frontier`

Frontier. AMD EPYC 7A53 64C nodes, 128 hwthreads, 512GB DDR4, 4 MI250X GPUs.

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `craygnu-mphipcc` (default) | specific | yes | `--machine=frontier:craygnu-mphipcc` |
| `craygnu` | specific | yes | `--machine=frontier:craygnu` |
| `craycray-mphipcc` | specific | yes | `--machine=frontier:craycray-mphipcc` |
| `craycray` | specific | yes | `--machine=frontier:craycray` |

### `fugaku`

RIKEN-CCS Fugaku: Fujitsu A64FX 48 cores/node.

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=fugaku:gnu` |
| `fj` | specific | yes | `--machine=fugaku:fj` |

### `ghci`

RHEL9 image(s), used for GitHub CI

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | yes | `--machine=ghci:gnu` |
| `intel` | none | yes | `--machine=ghci:intel` |
| `gnu-cuda` | none | yes | `--machine=ghci:gnu-cuda` |
| `gnu-hip` | none | yes | `--machine=ghci:gnu-hip` |

### `ghost`

SNL clust

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | generic | — | `--machine=ghost:intel` |

### `improv`

ANL LCRC cluster 825-node AMD 7713 2-sockets 128-cores per node

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=improv:gnu` |

### `itasca`

Itasca batch queue

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | none | — | `--machine=itasca:intel` |

### `jlse`

ANL experimental/evaluation cluster, batch system is cobalt

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=jlse:intel` |
| `intelgpu` | specific | yes | `--machine=jlse:intelgpu` |
| `gnu` | specific | yes | `--machine=jlse:gnu` |

### `lawrencium-lr3`

Lawrencium LR3 cluster at LBL, OS is Linux (intel), batch system is SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | — | `--machine=lawrencium-lr3:intel` |
| `gnu` | specific | — | `--machine=lawrencium-lr3:gnu` |

### `lawrencium-lr6`

Lawrencium LR6 cluster at LBL, OS is Linux (intel), batch system is SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | — | `--machine=lawrencium-lr6:intel` |
| `gnu` | specific | — | `--machine=lawrencium-lr6:gnu` |

### `linux-generic`

Linux workstation or laptop

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | — | `--machine=linux-generic:gnu` |

### `lobata`

FATES development machine at LBNL, System76 Thelio Massive Workstation Pop!_OS 20.04

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | generic | — | `--machine=lobata:gnu` |

### `mac`

Mac OS/X workstation or laptop

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | — | `--machine=mac:gnu` |

### `mappy`

Huge Linux workstation for Sandia climate scientists

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=mappy:gnu` |

### `melvin`

Linux workstation for Jenkins testing

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | — | `--machine=melvin:gnu` |
| `intel` | specific | — | `--machine=melvin:intel` |

### `mesabi`

Mesabi batch queue

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | none | — | `--machine=mesabi:intel` |

### `miller`

ORNL AF cluster 800-node AMD Epyc 2-sockets 64-cores per node

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=miller:gnu` |
| `cray` | specific | — | `--machine=miller:cray` |
| `intel` | generic | — | `--machine=miller:intel` |

### `modex`

Medium sized linux cluster at BNL, torque scheduler.

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | — | `--machine=modex:gnu` |

### `muller-cpu`

Muller CPU-only nodes on internal NERSC machine, similar to pm-cpu (very small)

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=muller-cpu:intel` |
| `gnu` | specific | yes | `--machine=muller-cpu:gnu` |
| `nvidia` | specific | yes | `--machine=muller-cpu:nvidia` |
| `amdclang` | specific | yes | `--machine=muller-cpu:amdclang` |

### `muller-gpu`

Muller GPU nodes on internal machine at NERSC. similar to pm-gpu

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | yes | `--machine=muller-gpu:gnugpu` |
| `gnu` | specific | yes | `--machine=muller-gpu:gnu` |
| `nvidiagpu` | specific | yes | `--machine=muller-gpu:nvidiagpu` |
| `nvidia` | specific | yes | `--machine=muller-gpu:nvidia` |
| `intelgpu` | specific | yes | `--machine=muller-gpu:intelgpu` |
| `intel` | specific | yes | `--machine=muller-gpu:intel` |

### `narwhal`

NavyDSRC Cray EX, os is CNL, 128 pes/node, batch system is PBS

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=narwhal:intel` |

### `oic5`

ORNL XK6, os is Linux, 32 pes/node, batch system is PBS

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | — | `--machine=oic5:gnu` |

### `onyx`

ERDC XC40, os is CNL, 44 pes/node, batch system is PBS

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=onyx:intel` |

### `pm-cpu`

Perlmutter CPU-only nodes at NERSC. Phase2 only: Each node has 2 AMD EPYC 7713 64-Core (Milan) 512GB

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=pm-cpu:intel` |
| `gnu` | specific | yes | `--machine=pm-cpu:gnu` |
| `nvidia` | specific | yes | `--machine=pm-cpu:nvidia` |
| `amdclang` | specific | yes | `--machine=pm-cpu:amdclang` |

### `pm-gpu`

Perlmutter GPU nodes at NERSC. Phase1 only: Each GPU node has single AMD EPYC 7713 64-Core (Milan) (256GB) and 4 nvidia A100's.

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | yes | `--machine=pm-gpu:gnugpu` |
| `gnu` | specific | yes | `--machine=pm-gpu:gnu` |
| `nvidiagpu` | specific | yes | `--machine=pm-gpu:nvidiagpu` |
| `nvidia` | specific | yes | `--machine=pm-gpu:nvidia` |
| `intelgpu` | specific | yes | `--machine=pm-gpu:intelgpu` |
| `intel` | specific | yes | `--machine=pm-gpu:intel` |

### `polaris`

ALCF Polaris 560 nodes, 2.8 GHz AMD EPYC Milan 7543P 32c CPU, 4 NVIDIA A100 GPUs

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | yes | `--machine=polaris:gnugpu` |
| `gnu` | specific | yes | `--machine=polaris:gnu` |
| `nvidiagpu` | specific | yes | `--machine=polaris:nvidiagpu` |
| `nvidia` | specific | yes | `--machine=polaris:nvidia` |

### `sandiatoss3`

SNL clust

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | generic | — | `--machine=sandiatoss3:intel` |

### `singularity`

Singularity container

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | none | — | `--machine=singularity:gnu` |

### `snl-blake`

Skylake Testbed machine

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel18` (default) | generic | — | `--machine=snl-blake:intel18` |

### `sooty`

PNL cluster, OS is Linux, batch system is SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | — | `--machine=sooty:intel` |
| `pgi` | specific | — | `--machine=sooty:pgi` |

### `spock`

Spock. NCCS moderate-security system that contains similar hardware and software as the upcoming Frontier system at ORNL.

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | — | `--machine=spock:gnu` |
| `cray` | specific | — | `--machine=spock:cray` |

### `sunspot`

ANL Sunspot Test and Development System (TDS), batch system is pbspro

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=sunspot:intel` |
| `intelgpu` | specific | yes | `--machine=sunspot:intelgpu` |
| `gnu` | specific | yes | `--machine=sunspot:gnu` |

### `swing`

ANL/LCRC Linux Cluster: 6x 128c EPYC nodes with 8x A100 GPUs

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `pgigpu` (default) | specific | — | `--machine=swing:pgigpu` |

### `tahoma`

EMSL, OS is Linux, SLURM

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | — | `--machine=tahoma:intel` |

### `tulip`

ORNL experimental/evaluation cluster

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=tulip:gnu` |

### `tuo`

LLNL Linux Cluster, AMD Instinct MI300A processors 84 cores/node (12 reserved), 4 accelerators/node, 512 GB memory, 1144 compute nodes

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `crayamd` (default) | specific | — | `--machine=tuo:crayamd` |
| `crayamd-mphipcc` | specific | yes | `--machine=tuo:crayamd-mphipcc` |

### `vista-gg`

vista at TACC https://docs.tacc.utexas.edu/hpc/vista (gg -- grace-grace) CPU-only: NVIDIA Grace CPU Superchip (72x2 or 144 cores)

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnu` (default) | specific | yes | `--machine=vista-gg:gnu` |
| `nvidia` | specific | yes | `--machine=vista-gg:nvidia` |

### `vista-gh`

vista at TACC https://docs.tacc.utexas.edu/hpc/vista gh (grace-hopper) GH200 Superchip -- Grace CPU (72 cores) and 1 NVIDIA H100 GPU

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `gnugpu` (default) | specific | yes | `--machine=vista-gh:gnugpu` |
| `gnu` | specific | yes | `--machine=vista-gh:gnu` |
| `nvidiagpu` | specific | yes | `--machine=vista-gh:nvidiagpu` |
| `nvidia` | specific | yes | `--machine=vista-gh:nvidia` |

### `warhawk`

AFRL Cray EX, os is CNL, 128 pes/node, batch system is PBS

| Compiler | modules | env vars | `install-moab.sh` flag |
|---|---|---|---|
| `intel` (default) | specific | yes | `--machine=warhawk:intel` |

