"""Main LigandPatcher class for integrating ligands into CHARMM-GUI systems."""

import os
import shutil
import logging
from pathlib import Path

from .utils import (
    backup_file, validate_system_directory, validate_ligand_directory,
    parse_gro_header, get_ligand_name_from_yml,
    find_ligand_itp_file, pdb_to_gro_line, get_equilibration_mdp_files,
    extract_atomtypes_from_ligand, get_ligand_atomtypes_from_itp,
    merge_atomtypes_to_forcefield, calculate_ligand_charge,
    add_position_restraints_to_itp,
    parse_ndx_file, write_ndx_file,
)


class LigandPatcher:
    """Patch a CHARMM-GUI membrane protein system with a CHARMM-GUI ligand."""

    def __init__(self, system_dir, ligand_dir, output_dir=None, dry_run=False,
                 add_counter_ions=True, restraint_force=1000.0, backup_suffix='.backup'):
        """
        Args:
            system_dir: Path to system-charmm-gui-xxx directory.
            ligand_dir: Path to ligand-charmm-gui-xxx directory.
            output_dir: Output directory. Defaults to system_dir (in-place).
            dry_run: If True, only show what would be done.
            add_counter_ions: If True, print gmx genion instructions for charged ligands.
            restraint_force: Force constant for position restraints (kJ/mol/nm²).
            backup_suffix: Suffix appended to backup copies of modified files.
        """
        self.system_dir = Path(system_dir)
        self.ligand_dir = Path(ligand_dir)
        self.output_dir = Path(output_dir) if output_dir else self.system_dir
        self.dry_run = dry_run
        self.add_counter_ions = add_counter_ions
        self.restraint_force = restraint_force
        self.backup_suffix = backup_suffix

        logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
        self.logger = logging.getLogger(__name__)

        self._setup_file_paths()
        self._validate_inputs()

    def _setup_file_paths(self):
        """Set up all file paths used by the patcher."""
        self.system_gro = self.system_dir / 'gromacs/step5_input.gro'
        self.system_top = self.system_dir / 'gromacs/topol.top'
        self.system_ndx = self.system_dir / 'gromacs/index.ndx'

        self.ligand_pdb = self.ligand_dir / 'ligandrm.pdb'
        self.ligand_yml = self.ligand_dir / 'ligandrm.yml'

        if self.output_dir != self.system_dir:
            self.output_gro = self.output_dir / 'gromacs/step5_input.gro'
            self.output_top = self.output_dir / 'gromacs/topol.top'
            self.output_ndx = self.output_dir / 'gromacs/index.ndx'
        else:
            self.output_gro = self.system_gro
            self.output_top = self.system_top
            self.output_ndx = self.system_ndx

    def _validate_inputs(self):
        self.logger.info("Validating input directories...")
        validate_system_directory(str(self.system_dir))
        validate_ligand_directory(str(self.ligand_dir))
        self.logger.info("Input validation successful")

    # ------------------------------------------------------------------
    # Main workflow
    # ------------------------------------------------------------------

    def patch(self):
        """Run the full patching workflow:

        0. Merge missing atomtypes into system forcefield.
        1. Add ligand coordinates to system GRO file.
        2. Update topology (include + molecules + position restraints).
        3. Handle charge neutralization instructions.
        4. Update equilibration restraints in MDP files.
        5. Update index file.
        """
        self.logger.info("Starting ligand patching process...")
        if self.dry_run:
            self.logger.info("DRY RUN MODE - No files will be modified")

        if self.output_dir != self.system_dir:
            self._copy_system_to_output()

        self.merge_atomtypes()
        ligand_atom_indices = self.add_ligand_coordinates()
        self.update_topology()
        self.handle_charge_neutralization()
        self.update_restraints()
        self._update_index_file(ligand_atom_indices)

        self.logger.info("Ligand patching completed successfully!")

    def _copy_system_to_output(self):
        if self.dry_run:
            self.logger.info(f"Would copy {self.system_dir} to {self.output_dir}")
            return
        self.logger.info(f"Copying system to output directory: {self.output_dir}")
        if self.output_dir.exists():
            shutil.rmtree(self.output_dir)
        shutil.copytree(self.system_dir, self.output_dir)

    # ------------------------------------------------------------------
    # Step 0: Atomtype merging
    # ------------------------------------------------------------------

    def merge_atomtypes(self):
        """Merge missing atomtypes from ligand forcefield into system forcefield.itp."""
        self.logger.info("Checking for missing atomtypes...")

        if self.dry_run:
            self.logger.info("Would check and merge missing atomtypes")
            return

        ligand_atomtypes = extract_atomtypes_from_ligand(str(self.ligand_dir))
        ligand_itp = find_ligand_itp_file(str(self.ligand_dir))
        used_types = get_ligand_atomtypes_from_itp(ligand_itp)

        merged = merge_atomtypes_to_forcefield(str(self.output_dir), ligand_atomtypes, used_types)
        if merged:
            self.logger.info(f"Merged {merged} missing atomtype(s) into forcefield.itp")
        else:
            self.logger.info("No missing atomtypes found")

    # ------------------------------------------------------------------
    # Step 1: Coordinate insertion
    # ------------------------------------------------------------------

    def add_ligand_coordinates(self):
        """Add ligand coordinates to the system GRO file.

        Returns a list of the new 1-based atom indices that were inserted.
        """
        self.logger.info("Step 1: Adding ligand coordinates...")

        ligand_atoms = self._parse_ligand_pdb()

        ref_gro = self.system_gro if self.dry_run else self.output_gro
        _, current_atom_count = parse_gro_header(str(ref_gro))
        new_atom_count = current_atom_count + len(ligand_atoms)

        ligand_atom_indices = list(
            range(current_atom_count + 1, current_atom_count + len(ligand_atoms) + 1)
        )

        if self.dry_run:
            self.logger.info(
                f"Would add {len(ligand_atoms)} ligand atoms to {self.output_gro}"
            )
            self.logger.info(
                f"Would update atom count from {current_atom_count} to {new_atom_count}"
            )
            return ligand_atom_indices

        backup_file(str(self.output_gro), backup_suffix=self.backup_suffix)

        with open(self.output_gro, 'r') as f:
            lines = f.readlines()

        box_line_idx = len(lines) - 1
        residue_number = self._get_next_residue_number(lines)

        ligand_lines = []
        for i, pdb_line in enumerate(ligand_atoms):
            gro_line = pdb_to_gro_line(
                pdb_line, current_atom_count + 1 + i, residue_number
            )
            ligand_lines.append(gro_line)

        lines = lines[:box_line_idx] + ligand_lines + [lines[box_line_idx]]
        lines[1] = f"{new_atom_count:5d}\n"

        with open(self.output_gro, 'w') as f:
            f.writelines(lines)

        self.logger.info(f"Added {len(ligand_atoms)} ligand atoms to {self.output_gro}")
        return ligand_atom_indices

    def _parse_ligand_pdb(self):
        """Return list of ATOM/HETATM lines from the ligand PDB file."""
        ligand_atoms = []
        with open(self.ligand_pdb, 'r') as f:
            for line in f:
                if line.startswith('ATOM') or line.startswith('HETATM'):
                    ligand_atoms.append(line.strip())
        if not ligand_atoms:
            raise ValueError(f"No ATOM/HETATM records found in {self.ligand_pdb}")
        return ligand_atoms

    def _get_next_residue_number(self, gro_lines):
        """Return the next available residue number from GRO atom lines."""
        max_res_num = 0
        for line in gro_lines[2:-1]:
            if line.strip():
                try:
                    max_res_num = max(max_res_num, int(line[:5]))
                except ValueError:
                    continue
        return max_res_num + 1

    # ------------------------------------------------------------------
    # Step 2: Topology update
    # ------------------------------------------------------------------

    def update_topology(self):
        """Copy ligand ITP, add #include and [molecules] entry."""
        self.logger.info("Step 2: Updating topology...")

        ligand_name = get_ligand_name_from_yml(str(self.ligand_yml))
        ligand_itp = find_ligand_itp_file(str(self.ligand_dir), ligand_name)

        if self.dry_run:
            self.logger.info(f"Would add ligand '{ligand_name}' to topology")
            self.logger.info(f"Would copy {ligand_itp} to system toppar directory")
            return

        self._copy_ligand_itp(ligand_itp, ligand_name)
        self._update_topology_file(ligand_name)
        self.logger.info(f"Updated topology for ligand '{ligand_name}'")

    def _copy_ligand_itp(self, ligand_itp, ligand_name):
        """Copy ligand ITP to system toppar and add position restraints."""
        toppar_dir = self.output_dir / 'gromacs/toppar'
        toppar_dir.mkdir(exist_ok=True)

        target_itp = toppar_dir / f'{ligand_name}.itp'
        shutil.copy2(ligand_itp, target_itp)
        self.logger.info(f"Copied {ligand_itp} to {target_itp}")

        if add_position_restraints_to_itp(str(target_itp)):
            self.logger.info(f"Added position restraints to {target_itp}")
        else:
            self.logger.info(f"Position restraints already exist in {target_itp}")

    def _update_topology_file(self, ligand_name):
        """Insert #include and [molecules] entry into topol.top."""
        backup_file(str(self.output_top), backup_suffix=self.backup_suffix)

        with open(self.output_top, 'r') as f:
            lines = f.readlines()

        include_line = f'#include "toppar/{ligand_name}.itp"\n'
        ligand_already_included = any(
            include_line.strip() in line.strip() for line in lines
        )

        # Find insertion point: after the last water model include, or before [system]
        _water_models = {'TIP3.itp', 'TIP4P.itp', 'SPC.itp', 'SPCE.itp', 'TIPS3P.itp'}
        include_idx = None
        molecules_idx = None

        for i, line in enumerate(lines):
            stripped = line.strip()
            if stripped.startswith('#include'):
                for wm in _water_models:
                    if wm in line:
                        include_idx = i + 1
                        break
            elif stripped == '[ molecules ]':
                molecules_idx = i
                break

        # Fallback: insert just before [system] if no water model found
        if include_idx is None:
            for i, line in enumerate(lines):
                if line.strip() == '[ system ]':
                    include_idx = i
                    break

        if include_idx is None:
            raise ValueError("Could not find insertion point for #include statement")
        if molecules_idx is None:
            raise ValueError("Could not find [molecules] section in topology")

        if not ligand_already_included:
            lines.insert(include_idx, include_line)
            self.logger.info("Added ligand include statement to topology")
            molecules_idx += 1

        # Find end of [molecules] section
        end_idx = len(lines)
        ligand_molecule_exists = False
        for i in range(molecules_idx + 2, len(lines)):
            if lines[i].strip() == '' or lines[i].startswith('['):
                end_idx = i
                break
            if lines[i].strip().startswith(ligand_name):
                ligand_molecule_exists = True
                self.logger.info(
                    f"Ligand '{ligand_name}' already exists in [molecules] section"
                )

        if not ligand_molecule_exists:
            lines.insert(end_idx, f'{ligand_name}   \t           1\n')
            self.logger.info(f"Added ligand '{ligand_name}' to [molecules] section")

        with open(self.output_top, 'w') as f:
            f.writelines(lines)

    # ------------------------------------------------------------------
    # Step 3: Charge neutralization instructions
    # ------------------------------------------------------------------

    def handle_charge_neutralization(self):
        """Print gmx genion instructions if the ligand carries a net charge.

        Counter ions are NOT added to [molecules] automatically because that
        would create a topology/coordinate mismatch.  The user must place ions
        with ``gmx genion`` after patching.
        """
        if not self.add_counter_ions:
            return

        self.logger.info("Checking ligand charge...")

        ligand_name = get_ligand_name_from_yml(str(self.ligand_yml))
        ligand_itp = self.output_dir / f'gromacs/toppar/{ligand_name}.itp'

        if not ligand_itp.exists():
            self.logger.warning(f"Ligand ITP not found: {ligand_itp}")
            return

        net_charge = calculate_ligand_charge(str(ligand_itp))

        if abs(net_charge) < 0.01:
            self.logger.info(f"Ligand is neutral (charge: {net_charge:.3f})")
            return

        if net_charge > 0:
            ion_type = 'CLA'
            ion_count = round(net_charge)
            sign = f"+{net_charge:.3f}"
        else:
            ion_type = 'SOD'
            ion_count = round(-net_charge)
            sign = f"{net_charge:.3f}"

        self.logger.warning(
            f"Ligand has a net charge of {sign}. "
            f"You need {ion_count} {ion_type} counter ion(s) to neutralise the system."
        )
        self.logger.warning(
            "Counter ions are NOT added automatically (doing so would create a "
            "topology/coordinate mismatch). After patching, run:\n\n"
            "  gmx grompp -f ions.mdp -c step5_input.gro -p topol.top -o ions.tpr\n"
            f"  gmx genion -s ions.tpr -o step5_input.gro -p topol.top "
            f"-pname NA -nname CL -neutral\n"
        )

    # ------------------------------------------------------------------
    # Step 4: MDP restraint update
    # ------------------------------------------------------------------

    def update_restraints(self):
        """Append -DPOSRES_LIGAND to the define line in all equilibration MDP files."""
        self.logger.info("Step 4: Updating restraints...")

        ligand_name = get_ligand_name_from_yml(str(self.ligand_yml))
        mdp_files = get_equilibration_mdp_files(str(self.output_dir))

        if not mdp_files:
            self.logger.warning("No equilibration MDP files found")
            return

        if self.dry_run:
            self.logger.info(
                f"Would update {len(mdp_files)} equilibration MDP file(s)"
            )
            return

        for mdp_file in mdp_files:
            self._update_mdp_restraints(mdp_file)

        self.logger.info(f"Updated restraints in {len(mdp_files)} equilibration MDP file(s)")

    def _update_mdp_restraints(self, mdp_file):
        """Append ligand restraint flags to the define line of one MDP file."""
        backup_file(mdp_file, backup_suffix=self.backup_suffix)

        with open(mdp_file, 'r') as f:
            lines = f.readlines()

        for i, line in enumerate(lines):
            if line.startswith('define'):
                if '-DPOSRES_LIGAND' not in line:
                    lines[i] = (
                        line.rstrip()
                        + f' -DPOSRES_LIGAND -DPOSRES_FC_LIGAND={self.restraint_force}\n'
                    )
                break

        with open(mdp_file, 'w') as f:
            f.writelines(lines)

    # ------------------------------------------------------------------
    # Step 5: Index file update
    # ------------------------------------------------------------------

    def _update_index_file(self, ligand_atom_indices):
        """Add ligand atom indices to [SOLU] and compound groups in index.ndx.

        GROMACS requires that every atom belongs to a tc_grps group.
        Ligand atoms should be part of [SOLU] (and any group that contains
        SOLU atoms, e.g. [SOLU_MEMB]).
        """
        if self.dry_run:
            self.logger.info(
                f"Would add {len(ligand_atom_indices)} ligand atoms to index groups"
            )
            return

        if not self.output_ndx.exists():
            self.logger.warning("Index file not found, skipping index update")
            return

        if not ligand_atom_indices:
            return

        backup_file(str(self.output_ndx), backup_suffix=self.backup_suffix)
        groups = parse_ndx_file(str(self.output_ndx))

        # Determine which groups should include the ligand atoms.
        # [SOLU] always gets them; any group whose name contains SOLU
        # (case-insensitive) or [System] also gets them.
        solu_atoms = set(groups.get('SOLU', []))
        groups_to_update = []
        for name in groups:
            if name == 'SOLU' or 'SOLU' in name.upper() or name == 'System':
                groups_to_update.append(name)

        for name in groups_to_update:
            existing = set(groups[name])
            new_indices = [idx for idx in ligand_atom_indices if idx not in existing]
            if new_indices:
                groups[name] = groups[name] + new_indices

        write_ndx_file(str(self.output_ndx), groups)
        self.logger.info(
            f"Added {len(ligand_atom_indices)} ligand atom(s) to index groups: "
            + ", ".join(f"[{g}]" for g in groups_to_update)
        )
