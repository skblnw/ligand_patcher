"""Utility functions for ligand patcher."""

import glob
import os
import shutil
from pathlib import Path

try:
    import yaml
except ImportError:
    # Fallback for simple YAML parsing if PyYAML not available
    class SimpleYAML:
        @staticmethod
        def safe_load(stream):
            """Simple YAML parser for basic key: value pairs."""
            data = {}
            for line in stream:
                line = line.strip()
                if line and not line.startswith('#') and ':' in line:
                    key, value = line.split(':', 1)
                    data[key.strip()] = value.strip()
            return data
    yaml = SimpleYAML()


def backup_file(filepath, backup_suffix=".backup"):
    """Create a backup copy of a file."""
    backup_path = str(filepath) + backup_suffix
    if os.path.exists(filepath) and not os.path.exists(backup_path):
        shutil.copy2(filepath, backup_path)
        return backup_path
    return None


def read_yaml_file(filepath):
    """Read and parse a YAML file."""
    try:
        with open(filepath, 'r') as f:
            return yaml.safe_load(f)
    except Exception as e:
        raise ValueError(f"Error reading YAML file {filepath}: {e}")


def parse_gro_header(gro_file):
    """Parse the header of a GRO file to get atom count."""
    with open(gro_file, 'r') as f:
        title = f.readline().strip()
        atom_count = int(f.readline().strip())
    return title, atom_count


def get_ligand_name_from_yml(yml_file):
    """Extract ligand residue name from YAML metadata."""
    data = read_yaml_file(yml_file)
    if 'newresn' in data:
        return data['newresn']
    elif 'orgresn' in data:
        return data['orgresn']
    else:
        raise ValueError(f"Could not find residue name in {yml_file}")


def find_ligand_itp_file(ligand_dir, ligand_name=None):
    """Find the ligand ITP file in the ligand directory.

    If ligand_name is given, prefer ``<ligand_name>.itp`` over other candidates.
    """
    gromacs_dir = os.path.join(ligand_dir, 'gromacs')
    if not os.path.exists(gromacs_dir):
        raise FileNotFoundError(f"GROMACS directory not found in {ligand_dir}")

    itp_files = [f for f in os.listdir(gromacs_dir) if f.endswith('.itp')]
    if not itp_files:
        raise FileNotFoundError(f"No ITP files found in {gromacs_dir}")

    # If we know the ligand name, try exact match first
    if ligand_name:
        exact = f"{ligand_name}.itp"
        if exact in itp_files:
            return os.path.join(gromacs_dir, exact)

    # Filter out known force field files
    force_field_files = {'charmm36.itp', 'forcefield.itp', 'atomtypes.itp'}
    ligand_itp_files = [f for f in itp_files if f not in force_field_files]

    if ligand_itp_files:
        return os.path.join(gromacs_dir, sorted(ligand_itp_files)[0])
    else:
        return os.path.join(gromacs_dir, sorted(itp_files)[0])


def validate_system_directory(system_dir):
    """Validate that system directory contains required files."""
    required_files = [
        'gromacs/step5_input.gro',
        'gromacs/topol.top',
        'gromacs/index.ndx',
    ]

    missing_files = []
    for file_path in required_files:
        full_path = os.path.join(system_dir, file_path)
        if not os.path.exists(full_path):
            missing_files.append(file_path)

    if missing_files:
        raise FileNotFoundError(f"Missing required files in {system_dir}: {missing_files}")


def validate_ligand_directory(ligand_dir):
    """Validate that ligand directory contains required files."""
    required_files = ['ligandrm.pdb', 'ligandrm.yml']

    missing_files = []
    for file_path in required_files:
        full_path = os.path.join(ligand_dir, file_path)
        if not os.path.exists(full_path):
            missing_files.append(file_path)

    if missing_files:
        raise FileNotFoundError(f"Missing required files in {ligand_dir}: {missing_files}")

    try:
        find_ligand_itp_file(ligand_dir)
    except FileNotFoundError as e:
        raise FileNotFoundError(f"Ligand ITP file validation failed: {e}")


def pdb_to_gro_line(pdb_line, atom_number, residue_number):
    """Convert a PDB ATOM/HETATM line to GRO format."""
    atom_name = pdb_line[12:16].strip()
    res_name = pdb_line[17:20].strip()
    x = float(pdb_line[30:38]) / 10.0  # Å → nm
    y = float(pdb_line[38:46]) / 10.0
    z = float(pdb_line[46:54]) / 10.0

    gro_line = (
        f"{residue_number:5d}{res_name:<5s}{atom_name:>5s}"
        f"{atom_number:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
    )
    return gro_line


def get_equilibration_mdp_files(system_dir):
    """Get list of equilibration MDP files in the system directory."""
    gromacs_dir = os.path.join(system_dir, 'gromacs')
    pattern = os.path.join(gromacs_dir, 'step6.*_equilibration.mdp')
    return sorted(glob.glob(pattern))


def extract_atomtypes_from_itp(itp_file):
    """Extract atomtype definitions from an ITP file."""
    atomtypes = {}
    in_atomtypes = False

    with open(itp_file, 'r') as f:
        for line in f:
            stripped = line.strip()
            if stripped == '[ atomtypes ]':
                in_atomtypes = True
                continue
            elif stripped.startswith('[') and in_atomtypes:
                break

            if in_atomtypes and stripped and not stripped.startswith(';'):
                parts = stripped.split()
                if len(parts) >= 7:
                    atomtypes[parts[0]] = stripped

    return atomtypes


def extract_atomtypes_from_ligand(ligand_dir):
    """Extract all unique atomtypes from ligand directory."""
    all_atomtypes = {}

    ligand_itp = find_ligand_itp_file(ligand_dir)
    all_atomtypes.update(extract_atomtypes_from_itp(ligand_itp))

    toppar_dir = os.path.join(ligand_dir, 'toppar')
    if os.path.exists(toppar_dir):
        for filename in os.listdir(toppar_dir):
            if filename.endswith('.itp'):
                all_atomtypes.update(
                    extract_atomtypes_from_itp(os.path.join(toppar_dir, filename))
                )

    gromacs_dir = os.path.join(ligand_dir, 'gromacs')
    if os.path.exists(gromacs_dir):
        for ff_file in ['charmm36.itp', 'forcefield.itp']:
            ff_path = os.path.join(gromacs_dir, ff_file)
            if os.path.exists(ff_path):
                all_atomtypes.update(extract_atomtypes_from_itp(ff_path))

    return all_atomtypes


def get_ligand_atomtypes_from_itp(itp_file):
    """Get set of atomtype names used in a ligand ITP file."""
    used_atomtypes = set()
    in_atoms = False

    with open(itp_file, 'r') as f:
        for line in f:
            stripped = line.strip()
            if stripped == '[ atoms ]':
                in_atoms = True
                continue
            elif stripped.startswith('[') and in_atoms:
                break

            if in_atoms and stripped and not stripped.startswith(';'):
                parts = stripped.split()
                if len(parts) >= 8:
                    used_atomtypes.add(parts[1])

    return used_atomtypes


def merge_atomtypes_to_forcefield(system_dir, ligand_atomtypes, used_types):
    """Merge missing atomtypes into system forcefield.itp.

    Returns the number of atomtypes merged, or 0 if none were missing.
    """
    forcefield_path = os.path.join(system_dir, 'gromacs', 'toppar', 'forcefield.itp')

    if not os.path.exists(forcefield_path):
        raise FileNotFoundError(f"Forcefield file not found: {forcefield_path}")

    existing_atomtypes = extract_atomtypes_from_itp(forcefield_path)

    missing_types = {
        t: ligand_atomtypes[t]
        for t in used_types
        if t not in existing_atomtypes and t in ligand_atomtypes
    }

    if not missing_types:
        return 0

    backup_file(forcefield_path)

    with open(forcefield_path, 'r') as f:
        lines = f.readlines()

    # Find insertion point: end of [ atomtypes ] section
    insert_idx = None
    in_atomtypes = False
    for i, line in enumerate(lines):
        if '[ atomtypes ]' in line:
            in_atomtypes = True
        elif in_atomtypes and line.strip().startswith('['):
            insert_idx = i
            break

    if insert_idx is None:
        # No section follows atomtypes — insert after last non-empty/non-comment line
        for i in range(len(lines) - 1, -1, -1):
            if lines[i].strip() and not lines[i].strip().startswith(';'):
                insert_idx = i + 1
                break

    if insert_idx is not None:
        lines.insert(insert_idx, '; Added atomtypes from ligand\n')
        insert_idx += 1
        for atomtype, definition in sorted(missing_types.items()):
            lines.insert(insert_idx, definition + '\n')
            insert_idx += 1
        lines.insert(insert_idx, '\n')

    with open(forcefield_path, 'w') as f:
        f.writelines(lines)

    return len(missing_types)


def calculate_ligand_charge(itp_file):
    """Calculate the net charge of a ligand from its ITP file."""
    total_charge = 0.0
    in_atoms = False

    with open(itp_file, 'r') as f:
        for line in f:
            stripped = line.strip()
            if stripped == '[ atoms ]':
                in_atoms = True
                continue
            elif stripped.startswith('[') and in_atoms:
                break

            if in_atoms and stripped and not stripped.startswith(';'):
                parts = stripped.split()
                if len(parts) >= 7:
                    total_charge += float(parts[6])

    return round(total_charge, 3)


def generate_position_restraints(itp_file):
    """Generate position restraints section for ligand ITP file.

    Restrains all heavy atoms (mass > 2.0) using the POSRES_FC_LIGAND
    preprocessor variable, which is set via the MDP ``define`` line.
    """
    heavy_atoms = []
    in_atoms = False

    with open(itp_file, 'r') as f:
        for line in f:
            stripped = line.strip()
            if stripped == '[ atoms ]':
                in_atoms = True
                continue
            elif stripped.startswith('[') and in_atoms:
                break

            if in_atoms and stripped and not stripped.startswith(';'):
                parts = stripped.split()
                if len(parts) >= 8:
                    atom_number = int(parts[0])
                    mass = float(parts[7])
                    if mass > 2.0:
                        heavy_atoms.append(atom_number)

    restraints = [
        '\n#ifdef POSRES_LIGAND\n',
        '[ position_restraints ]\n',
        '; atom  funct  fcx        fcy        fcz\n',
    ]
    for atom_num in heavy_atoms:
        restraints.append(
            f'{atom_num:6d}     1  POSRES_FC_LIGAND  POSRES_FC_LIGAND  POSRES_FC_LIGAND\n'
        )
    restraints.append('#endif\n')
    return restraints


def add_position_restraints_to_itp(itp_file):
    """Append position restraints section to ligand ITP file.

    Returns True if restraints were added, False if they already existed.
    """
    with open(itp_file, 'r') as f:
        lines = f.readlines()

    if any('position_restraints' in line for line in lines):
        return False

    restraints = generate_position_restraints(itp_file)
    lines.extend(restraints)

    with open(itp_file, 'w') as f:
        f.writelines(lines)

    return True


# ---------------------------------------------------------------------------
# NDX (GROMACS index file) utilities
# ---------------------------------------------------------------------------

def parse_ndx_file(filepath):
    """Parse a GROMACS NDX file into an ordered dict of group→atom list.

    Atom indices in the returned lists are 1-based integers, matching the
    GROMACS convention used in the NDX file itself.
    """
    groups = {}
    current_group = None

    with open(filepath, 'r') as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith('[') and stripped.endswith(']'):
                current_group = stripped[1:-1].strip()
                groups[current_group] = []
            elif current_group is not None and stripped:
                groups[current_group].extend(int(x) for x in stripped.split())

    return groups


def write_ndx_file(filepath, groups):
    """Write a GROMACS NDX file from a dict of group→atom list."""
    with open(filepath, 'w') as f:
        for group_name, atoms in groups.items():
            f.write(f'[ {group_name} ]\n')
            # Write up to 15 indices per line (standard GROMACS formatting)
            for i in range(0, len(atoms), 15):
                chunk = atoms[i:i + 15]
                f.write(' '.join(f'{a:4d}' for a in chunk) + '\n')
            f.write('\n')
