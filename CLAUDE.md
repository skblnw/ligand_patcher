# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

GROMACS Ligand Patcher is a Python package that automates integrating ligands into CHARMM-GUI generated membrane protein systems for GROMACS MD simulations. It handles coordinate insertion, topology updates, atomtype merging, charge neutralization, and equilibration restraint configuration.

## Installation & Setup

```bash
# Conda (recommended)
conda env create -f environment.yml
conda activate ligand-patcher

# Or pip editable install
pip install -e .
pip install -e ".[dev]"   # includes pytest, black, flake8
```

## Common Commands

```bash
# Run tests
pytest tests/                        # full test suite
pytest tests/test_patcher.py -v      # single test file verbose

# Standalone test scripts
python test_installation.py          # comprehensive checks
./quick_test.sh                      # install in temp venv and smoke-test

# Lint/format
black ligand_patcher/
flake8 ligand_patcher/

# CLI usage
ligand-patcher --version
ligand-patcher patch system-dir ligand-dir --dry-run --verbose
ligand-patcher patch system-dir ligand-dir --output patched-system
ligand-patcher patch system-dir ligand-dir --no-counter-ions --restraint-force 2000
```

## Package Architecture

The package lives in `ligand_patcher/`:

- **`patcher.py`** — `LigandPatcher` class; the single orchestrator that drives all steps in `patch()`: `merge_atomtypes → add_ligand_coordinates → update_topology → handle_charge_neutralization → update_restraints`
- **`cli.py`** — argparse CLI wrapping `LigandPatcher`; entry point is `ligand_patcher.cli:main` registered as the `ligand-patcher` command
- **`utils.py`** — stateless helper functions (file I/O, format conversions, validation); all imported by `patcher.py`. Has a built-in fallback YAML parser so `PyYAML` is optional.

### Patching steps in order

| Step | Method | What it does |
|------|--------|-------------|
| 0 | `merge_atomtypes()` | Extracts atomtypes from ligand forcefield and merges missing ones into `toppar/forcefield.itp` |
| 1 | `add_ligand_coordinates()` | Converts `ligandrm.pdb` ATOM records → GRO format (Å→nm), appends to `step5_input.gro`, updates atom count |
| 2 | `update_topology()` | Copies ligand ITP to `toppar/`, adds `#include` after `TIP3.itp`, appends ligand entry to `[molecules]`, adds `[position_restraints]` section |
| 3 | `handle_charge_neutralization()` | Reads charge from `[atoms]` section of ITP; adds CLA (positive ligand) or SOD (negative) to `[molecules]`. Counter ions are topology-only — `gmx genion` places them. |
| 4 | `update_restraints()` | Appends `-DPOSRES_LIGAND -DPOSRES_FC_LIGAND=<force>` to `define` line in all `step6.X_equilibration.mdp` files |

### Required directory layout (inputs)

```
system-charmm-gui-xxx/gromacs/
    step5_input.gro      # system coordinates
    topol.top            # must contain TIP3.itp include and [molecules]
    index.ndx
    step6.X_equilibration.mdp

ligand-charmm-gui-xxx/
    ligandrm.pdb         # ATOM records only
    ligandrm.yml         # must contain `newresn` key (ligand name)
    gromacs/
        LIGAND.itp       # must contain [moleculetype] and [atoms]
```

## Key Behaviours

- **Dry run**: no files are modified; `--dry-run` on CLI or `dry_run=True` in `LigandPatcher`
- **Backups**: every modified file gets a `.backup` copy before writing (configurable suffix via `--backup-suffix`)
- **Idempotency guards**: `_update_topology_file` checks whether the include statement and `[molecules]` entry already exist before inserting
- **Index file**: the `_update_index_file` method currently only logs a warning — adding ligand atoms to the `[SOLU]` group in `index.ndx` is a manual step

## Test Data

`test_data/` contains sample CHARMM-GUI directories. `tests/test_patcher.py` creates its own minimal fixtures in a temp directory via `setup_method`/`teardown_method` (no external data dependency).

## GROMACS Simulation Workflow (post-patching)

```bash
cd patched-system/gromacs/

# For charged ligands: place counter ions first
gmx grompp -f ions.mdp -c step5_input.gro -p topol.top -o ions.tpr
gmx genion -s ions.tpr -o step5_input.gro -p topol.top -pname NA -nname CL -neutral

# Minimization (use gmx_d if single precision fails)
gmx grompp -f step6.0_minimization.mdp -o step6.0_minimization.tpr \
    -c step5_input.gro -r step5_input.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step6.0_minimization

# Equilibration (steps 6.1–6.6, each using previous .gro as input)
gmx grompp -f step6.1_equilibration.mdp -o step6.1_equilibration.tpr \
    -c step6.0_minimization.gro -r step5_input.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step6.1_equilibration

# Production
gmx grompp -f step7_production.mdp -o step7_1.tpr \
    -c step6.6_equilibration.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step7_1

# MPI parallel: mpirun -np $NUM_CPU gmx mdrun -ntomp 1
```
