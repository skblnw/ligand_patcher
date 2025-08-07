"""Utility functions for ligand patcher."""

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


def update_gro_header(gro_file, new_atom_count):
    """Update the atom count in a GRO file header."""
    with open(gro_file, 'r') as f:
        lines = f.readlines()
    
    lines[1] = f"{new_atom_count:5d}\n"
    
    with open(gro_file, 'w') as f:
        f.writelines(lines)


def get_ligand_name_from_yml(yml_file):
    """Extract ligand residue name from YAML metadata."""
    data = read_yaml_file(yml_file)
    if 'newresn' in data:
        return data['newresn']
    elif 'orgresn' in data:
        return data['orgresn'] 
    else:
        raise ValueError(f"Could not find residue name in {yml_file}")


def find_ligand_itp_file(ligand_dir):
    """Find the ligand ITP file in the ligand directory."""
    gromacs_dir = os.path.join(ligand_dir, 'gromacs')
    if not os.path.exists(gromacs_dir):
        raise FileNotFoundError(f"GROMACS directory not found in {ligand_dir}")
    
    # Look for ITP files
    itp_files = [f for f in os.listdir(gromacs_dir) if f.endswith('.itp')]
    if not itp_files:
        raise FileNotFoundError(f"No ITP files found in {gromacs_dir}")
    
    # Filter out common force field files and prefer ligand-specific ITP
    force_field_files = ['charmm36.itp', 'forcefield.itp', 'atomtypes.itp']
    ligand_itp_files = [f for f in itp_files if f not in force_field_files]
    
    if ligand_itp_files:
        # Return the first ligand-specific ITP file
        return os.path.join(gromacs_dir, ligand_itp_files[0])
    else:
        # Fall back to first ITP file if no ligand-specific found
        return os.path.join(gromacs_dir, itp_files[0])


def validate_system_directory(system_dir):
    """Validate that system directory contains required files."""
    required_files = [
        'gromacs/step5_input.gro',
        'gromacs/topol.top',
        'gromacs/index.ndx'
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
    required_files = [
        'ligandrm.pdb',
        'ligandrm.yml'
    ]
    
    missing_files = []
    for file_path in required_files:
        full_path = os.path.join(ligand_dir, file_path)
        if not os.path.exists(full_path):
            missing_files.append(file_path)
    
    if missing_files:
        raise FileNotFoundError(f"Missing required files in {ligand_dir}: {missing_files}")
    
    # Also check for ITP file
    try:
        find_ligand_itp_file(ligand_dir)
    except FileNotFoundError as e:
        raise FileNotFoundError(f"Ligand ITP file validation failed: {e}")


def pdb_to_gro_line(pdb_line, atom_number, residue_number):
    """Convert a PDB ATOM line to GRO format."""
    # Parse PDB line
    atom_name = pdb_line[12:16].strip()
    res_name = pdb_line[17:20].strip()
    x = float(pdb_line[30:38]) / 10.0  # Convert Å to nm
    y = float(pdb_line[38:46]) / 10.0
    z = float(pdb_line[46:54]) / 10.0
    
    # Format as GRO line: residue_num + residue_name + atom_name + atom_num + x + y + z
    gro_line = f"{residue_number:5d}{res_name:<5s}{atom_name:>5s}{atom_number:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
    return gro_line


def get_equilibration_mdp_files(system_dir):
    """Get list of equilibration MDP files in the system directory."""
    gromacs_dir = os.path.join(system_dir, 'gromacs')
    mdp_files = []
    
    # Look for step6.X_equilibration.mdp files
    for i in range(1, 10):  # step6.1 through step6.9
        mdp_file = os.path.join(gromacs_dir, f'step6.{i}_equilibration.mdp')
        if os.path.exists(mdp_file):
            mdp_files.append(mdp_file)
    
    return mdp_files


def extract_atomtypes_from_itp(itp_file):
    """Extract atomtype definitions from an ITP file."""
    atomtypes = {}
    in_atomtypes = False
    
    with open(itp_file, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Check for atomtypes section
            if line == '[ atomtypes ]':
                in_atomtypes = True
                continue
            elif line.startswith('[') and in_atomtypes:
                in_atomtypes = False
                break
            
            # Parse atomtype lines
            if in_atomtypes and line and not line.startswith(';'):
                parts = line.split()
                if len(parts) >= 7:  # Standard atomtype format
                    name = parts[0]
                    atomtypes[name] = line
    
    return atomtypes


def extract_atomtypes_from_ligand(ligand_dir):
    """Extract all unique atomtypes from ligand directory."""
    all_atomtypes = {}
    
    # Check main ligand ITP
    ligand_itp = find_ligand_itp_file(ligand_dir)
    itp_atomtypes = extract_atomtypes_from_itp(ligand_itp)
    all_atomtypes.update(itp_atomtypes)
    
    # Check toppar directory for additional force field files
    toppar_dir = os.path.join(ligand_dir, 'toppar')
    if os.path.exists(toppar_dir):
        for filename in os.listdir(toppar_dir):
            if filename.endswith('.itp'):
                itp_path = os.path.join(toppar_dir, filename)
                atomtypes = extract_atomtypes_from_itp(itp_path)
                all_atomtypes.update(atomtypes)
    
    # Also check ligand gromacs directory
    gromacs_dir = os.path.join(ligand_dir, 'gromacs')
    if os.path.exists(gromacs_dir):
        # Look for charmm36.itp or forcefield.itp
        for ff_file in ['charmm36.itp', 'forcefield.itp']:
            ff_path = os.path.join(gromacs_dir, ff_file)
            if os.path.exists(ff_path):
                atomtypes = extract_atomtypes_from_itp(ff_path)
                all_atomtypes.update(atomtypes)
    
    return all_atomtypes


def get_ligand_atomtypes_from_itp(itp_file):
    """Get list of atomtypes used in a ligand ITP file."""
    used_atomtypes = set()
    in_atoms = False
    
    with open(itp_file, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Check for atoms section
            if line == '[ atoms ]':
                in_atoms = True
                continue
            elif line.startswith('[') and in_atoms:
                in_atoms = False
                break
            
            # Parse atom lines
            if in_atoms and line and not line.startswith(';'):
                parts = line.split()
                if len(parts) >= 8:  # Standard atom format
                    atomtype = parts[1]
                    used_atomtypes.add(atomtype)
    
    return used_atomtypes


def merge_atomtypes_to_forcefield(system_dir, ligand_atomtypes, used_types):
    """Merge missing atomtypes into system forcefield.itp."""
    forcefield_path = os.path.join(system_dir, 'gromacs', 'toppar', 'forcefield.itp')
    
    if not os.path.exists(forcefield_path):
        raise FileNotFoundError(f"Forcefield file not found: {forcefield_path}")
    
    # Read existing atomtypes
    existing_atomtypes = extract_atomtypes_from_itp(forcefield_path)
    
    # Find missing atomtypes
    missing_types = {}
    for atomtype in used_types:
        if atomtype not in existing_atomtypes and atomtype in ligand_atomtypes:
            missing_types[atomtype] = ligand_atomtypes[atomtype]
    
    if not missing_types:
        return False  # No missing atomtypes
    
    # Backup forcefield.itp
    backup_file(forcefield_path)
    
    # Read forcefield file
    with open(forcefield_path, 'r') as f:
        lines = f.readlines()
    
    # Find insertion point (end of atomtypes section)
    insert_idx = None
    in_atomtypes = False
    for i, line in enumerate(lines):
        if '[ atomtypes ]' in line:
            in_atomtypes = True
        elif in_atomtypes and line.strip().startswith('['):
            insert_idx = i
            break
    
    if insert_idx is None:
        # If no section after atomtypes, insert at end of file
        for i in range(len(lines) - 1, -1, -1):
            if lines[i].strip() and not lines[i].strip().startswith(';'):
                insert_idx = i + 1
                break
    
    # Insert missing atomtypes
    if insert_idx is not None:
        # Add comment
        lines.insert(insert_idx, '; Added atomtypes from ligand\n')
        insert_idx += 1
        
        # Add each missing atomtype
        for atomtype, definition in sorted(missing_types.items()):
            lines.insert(insert_idx, definition + '\n')
            insert_idx += 1
        
        # Add blank line
        lines.insert(insert_idx, '\n')
    
    # Write updated file
    with open(forcefield_path, 'w') as f:
        f.writelines(lines)
    
    return True


def calculate_ligand_charge(itp_file):
    """Calculate the net charge of a ligand from its ITP file."""
    total_charge = 0.0
    in_atoms = False
    
    with open(itp_file, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Check for atoms section
            if line == '[ atoms ]':
                in_atoms = True
                continue
            elif line.startswith('[') and in_atoms:
                in_atoms = False
                break
            
            # Parse atom lines
            if in_atoms and line and not line.startswith(';'):
                parts = line.split()
                if len(parts) >= 7:  # Standard atom format
                    charge = float(parts[6])
                    total_charge += charge
    
    return round(total_charge, 3)


def generate_position_restraints(itp_file, force_constant=1000.0):
    """Generate position restraints section for ligand ITP file."""
    heavy_atoms = []
    in_atoms = False
    
    with open(itp_file, 'r') as f:
        for line in f:
            line = line.strip()
            
            # Check for atoms section
            if line == '[ atoms ]':
                in_atoms = True
                continue
            elif line.startswith('[') and in_atoms:
                in_atoms = False
                break
            
            # Parse atom lines to find heavy atoms
            if in_atoms and line and not line.startswith(';'):
                parts = line.split()
                if len(parts) >= 8:  # Standard atom format
                    atom_number = int(parts[0])
                    atom_name = parts[4]
                    mass = float(parts[7])
                    
                    # Heavy atoms have mass > 2.0 (excludes H)
                    if mass > 2.0:
                        heavy_atoms.append(atom_number)
    
    # Generate position restraints section
    restraints = []    
    restraints.append('\n#ifdef POSRES_LIGAND\n')
    restraints.append('[ position_restraints ]\n')
    restraints.append('; atom  funct  fcx        fcy        fcz\n')
    
    for atom_num in heavy_atoms:
        restraints.append(f'{atom_num:6d}     1  POSRES_FC_LIGAND  POSRES_FC_LIGAND  POSRES_FC_LIGAND\n')
    
    restraints.append('#endif\n')
    
    return restraints


def add_position_restraints_to_itp(itp_file):
    """Add position restraints section to ligand ITP file."""
    # Read ITP file
    with open(itp_file, 'r') as f:
        lines = f.readlines()
    
    # Check if position restraints already exist
    for line in lines:
        if 'position_restraints' in line:
            return False  # Already has restraints
    
    # Generate restraints
    restraints = generate_position_restraints(itp_file)
    
    # Find end of file or last section
    insert_idx = len(lines)
    
    # Add restraints at end
    lines.extend(restraints)
    
    # Write updated file
    with open(itp_file, 'w') as f:
        f.writelines(lines)
    
    return True