#!/bin/bash

#===============================================================================
# GROMACS Automated System Preparation for Protein-Ligand Complexes
#===============================================================================
# This script automates the setup of MD simulations for protein-ligand systems
# Usage: ./gromacs_auto_setup.sh config.txt
#
# The config file should define:
#   PROTEIN_PDB      - Protein PDB file
#   LIGAND_PDBS      - Space-separated list of ligand PDB files
#   LIGAND_ITPS      - Space-separated list of ligand ITP topology files
#   LIGAND_NAMES     - Space-separated list of ligand residue names (for topology)
#   FORCEFIELD       - Forcefield selection (default: 1 for CHARMM36)
#   WATER_MODEL      - Water model selection (default: 1 for TIP3P)
#   N_TERM           - N-terminus selection (default: 0)
#   C_TERM           - C-terminus selection (default: 1)
#   BOX_TYPE         - Box type (default: cubic)
#   BOX_DISTANCE     - Distance from solute to box edge in nm (default: 3.0)
#   ION_CONC         - Ion concentration in M (default: 0.15)
#   CATION           - Cation name (default: MG)
#   ANION            - Anion name (default: CL)
#   PROJECT_NAME     - Name for the project/output files
#   MAXWARN_IONS     - Max warnings for ion grompp (default: 17)
#   MAXWARN_EM       - Max warnings for EM grompp (default: 2)
#===============================================================================

set -e  # Exit on error

#-------------------------------------------------------------------------------
# Default Configuration
#-------------------------------------------------------------------------------
FORCEFIELD=1        # 1 = CHARMM36
WATER_MODEL=1       # 1 = TIP3P
N_TERM=0            # N-terminus treatment
C_TERM=1            # C-terminus treatment
BOX_TYPE="cubic"
BOX_DISTANCE=3.0
ION_CONC=0.15
CATION="MG"
ANION="CL"
PROJECT_NAME="complex"
MAXWARN_IONS=17
MAXWARN_EM=2
FORCEFIELD_DIR=""   # Optional: path to custom forcefield directory

#-------------------------------------------------------------------------------
# Color Output Functions
#-------------------------------------------------------------------------------
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

log_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

log_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

#-------------------------------------------------------------------------------
# Usage Information
#-------------------------------------------------------------------------------
usage() {
    echo "Usage: $0 <config_file>"
    echo ""
    echo "The config file should contain variable assignments, one per line."
    echo "Example config file:"
    echo "----------------------------------------"
    echo "PROTEIN_PDB=C2ST_GG.pdb"
    echo "LIGAND_PDBS=\"paps_charmm_reorder.pdb 8mer_charmm.pdb\""
    echo "LIGAND_ITPS=\"PAPS_REDD_GMX.itp CARA.itp\""
    echo "LIGAND_NAMES=\"PAPS CARA\""
    echo "PROJECT_NAME=C2ST_PAPS_8mer"
    echo "FORCEFIELD=1"
    echo "WATER_MODEL=1"
    echo "N_TERM=0"
    echo "C_TERM=1"
    echo "BOX_DISTANCE=3.0"
    echo "ION_CONC=0.15"
    echo "CATION=MG"
    echo "ANION=CL"
    echo "----------------------------------------"
    exit 1
}

#-------------------------------------------------------------------------------
# Parse Config File
#-------------------------------------------------------------------------------
parse_config() {
    local config_file="$1"
    
    if [[ ! -f "$config_file" ]]; then
        log_error "Config file not found: $config_file"
        exit 1
    fi
    
    log_info "Reading configuration from: $config_file"
    
    # Source the config file (allows shell variable expansion)
    source "$config_file"
    
    # Validate required parameters
    if [[ -z "${PROTEIN_PDB:-}" ]]; then
        log_error "PROTEIN_PDB not defined in config file"
        exit 1
    fi
    
    if [[ -z "${LIGAND_PDBS:-}" ]]; then
        log_error "LIGAND_PDBS not defined in config file"
        exit 1
    fi
    
    if [[ -z "${LIGAND_ITPS:-}" ]]; then
        log_error "LIGAND_ITPS not defined in config file"
        exit 1
    fi
    
    if [[ -z "${LIGAND_NAMES:-}" ]]; then
        log_error "LIGAND_NAMES not defined in config file"
        exit 1
    fi
}

#-------------------------------------------------------------------------------
# Check Input Files Exist
#-------------------------------------------------------------------------------
check_input_files() {
    log_info "Checking input files..."
    
    # Check protein PDB
    if [[ ! -f "$PROTEIN_PDB" ]]; then
        log_error "Protein PDB file not found: $PROTEIN_PDB"
        exit 1
    fi
    log_success "Found protein PDB: $PROTEIN_PDB"
    
    # Check ligand PDBs
    for pdb in $LIGAND_PDBS; do
        if [[ ! -f "$pdb" ]]; then
            log_error "Ligand PDB file not found: $pdb"
            exit 1
        fi
        log_success "Found ligand PDB: $pdb"
    done
    
    # Check ligand ITPs
    for itp in $LIGAND_ITPS; do
        if [[ ! -f "$itp" ]]; then
            log_error "Ligand ITP file not found: $itp"
            exit 1
        fi
        log_success "Found ligand ITP: $itp"
    done
    
    # Check MDP files in input directory
    if [[ ! -d "input" ]]; then
        log_error "input/ directory not found. Please create it with ions.mdp, em.mdp, nvt.mdp, npt.mdp, md_300.mdp"
        exit 1
    fi
    
    for mdp in ions.mdp em.mdp nvt.mdp npt.mdp md_300.mdp; do
        if [[ ! -f "input/$mdp" ]]; then
            log_error "MDP file not found: input/$mdp"
            exit 1
        fi
        log_success "Found MDP file: input/$mdp"
    done
    
    # Check forcefield directory if specified
    if [[ -n "${FORCEFIELD_DIR:-}" ]]; then
        if [[ ! -d "$FORCEFIELD_DIR" ]]; then
            log_error "Forcefield directory not found: $FORCEFIELD_DIR"
            exit 1
        fi
        log_success "Found forcefield directory: $FORCEFIELD_DIR"
    fi
}

#-------------------------------------------------------------------------------
# Step 1: Process Protein with pdb2gmx
#-------------------------------------------------------------------------------
process_protein() {
    log_info "Step 1: Processing protein with pdb2gmx..."
    
    local protein_base="${PROTEIN_PDB%.pdb}"
    
    # Create input for interactive prompts
    # Format: forcefield, water model, [N-term, C-term if needed]
    cat > pdb2gmx_input.txt << EOF
$FORCEFIELD
$WATER_MODEL
$N_TERM
$C_TERM
EOF
    
    # Run pdb2gmx
    gmx pdb2gmx -f "$PROTEIN_PDB" -o "${protein_base}.gro" -ignh -merge all -ter < pdb2gmx_input.txt 2>&1 | tee pdb2gmx.log
    
    # Check output
    if [[ ! -f "${protein_base}.gro" ]]; then
        log_error "pdb2gmx failed to generate ${protein_base}.gro"
        exit 1
    fi
    
    if [[ ! -f "topol.top" ]]; then
        log_error "pdb2gmx failed to generate topol.top"
        exit 1
    fi
    
    # Store the protein GRO filename for later
    PROTEIN_GRO="${protein_base}.gro"
    
    # Backup original topology
    cp topol.top topol_backup.top
    
    log_success "Protein processed successfully"
    rm -f pdb2gmx_input.txt
}

#-------------------------------------------------------------------------------
# Step 2: Convert Ligand PDBs to GRO
#-------------------------------------------------------------------------------
convert_ligands() {
    log_info "Step 2: Converting ligand PDB files to GRO format..."
    
    LIGAND_GROS=""
    for pdb in $LIGAND_PDBS; do
        local base="${pdb%.pdb}"
        local gro="${base}.gro"
        
        # Check if already a GRO file
        if [[ "$pdb" == *.gro ]]; then
            LIGAND_GROS="$LIGAND_GROS $pdb"
            log_info "Ligand $pdb is already in GRO format"
        else
            gmx editconf -f "$pdb" -o "$gro" 2>&1 | tee "editconf_${base}.log"
            
            if [[ ! -f "$gro" ]]; then
                log_error "Failed to convert $pdb to GRO format"
                exit 1
            fi
            
            LIGAND_GROS="$LIGAND_GROS $gro"
            log_success "Converted $pdb to $gro"
        fi
    done
    
    # Trim leading space
    LIGAND_GROS="${LIGAND_GROS# }"
}

#-------------------------------------------------------------------------------
# Step 3: Combine Structures
#-------------------------------------------------------------------------------
combine_structures() {
    log_info "Step 3: Combining protein and ligand structures..."
    
    # Create a Python script to properly combine GRO files
    cat > combine_gro.py << 'PYTHON_SCRIPT'
#!/usr/bin/env python3
"""Combine multiple GRO files into a single file with correct atom/residue numbering."""

import sys

def parse_gro(filename):
    """Parse a GRO file and return header, atoms, and box."""
    with open(filename, 'r') as f:
        lines = f.readlines()
    
    header = lines[0].strip()
    n_atoms = int(lines[1].strip())
    atoms = []
    
    for i in range(2, 2 + n_atoms):
        line = lines[i]
        atoms.append({
            'resnum': int(line[0:5]),
            'resname': line[5:10].strip(),
            'atomname': line[10:15].strip(),
            'atomnum': int(line[15:20]),
            'x': float(line[20:28]),
            'y': float(line[28:36]),
            'z': float(line[36:44]),
            'vx': float(line[44:52]) if len(line) > 44 else 0.0,
            'vy': float(line[52:60]) if len(line) > 52 else 0.0,
            'vz': float(line[60:68]) if len(line) > 60 else 0.0,
        })
    
    box = lines[2 + n_atoms].strip()
    return header, atoms, box

def write_gro(filename, title, atoms, box):
    """Write atoms to a GRO file."""
    with open(filename, 'w') as f:
        f.write(f"{title}\n")
        f.write(f"{len(atoms):5d}\n")
        
        for i, atom in enumerate(atoms):
            resnum = (atom['resnum'] - 1) % 99999 + 1
            atomnum = (i + 1) % 100000
            
            line = f"{resnum:5d}{atom['resname']:<5s}{atom['atomname']:>5s}{atomnum:5d}"
            line += f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}"
            if atom.get('vx', 0) != 0 or atom.get('vy', 0) != 0 or atom.get('vz', 0) != 0:
                line += f"{atom['vx']:8.4f}{atom['vy']:8.4f}{atom['vz']:8.4f}"
            f.write(line + "\n")
        
        f.write(f"{box}\n")

def main():
    if len(sys.argv) < 4:
        print("Usage: combine_gro.py output.gro input1.gro input2.gro [input3.gro ...]")
        sys.exit(1)
    
    output_file = sys.argv[1]
    input_files = sys.argv[2:]
    
    all_atoms = []
    box = None
    
    for gro_file in input_files:
        header, atoms, file_box = parse_gro(gro_file)
        
        # Renumber residues to continue from last
        if all_atoms:
            last_resnum = all_atoms[-1]['resnum']
            offset = last_resnum
            for atom in atoms:
                atom['resnum'] += offset
        
        all_atoms.extend(atoms)
        
        # Use box from first file (protein)
        if box is None:
            box = file_box
    
    write_gro(output_file, "Combined system", all_atoms, box)
    print(f"Combined {len(input_files)} files into {output_file}")
    print(f"Total atoms: {len(all_atoms)}")

if __name__ == "__main__":
    main()
PYTHON_SCRIPT
    
    # Run the combination script
    python3 combine_gro.py combo.gro "$PROTEIN_GRO" $LIGAND_GROS
    
    if [[ ! -f "combo.gro" ]]; then
        log_error "Failed to create combined structure file"
        exit 1
    fi
    
    log_success "Combined structures saved to combo.gro"
    rm -f combine_gro.py
}

#-------------------------------------------------------------------------------
# Step 4: Modify Topology to Include Ligands
#-------------------------------------------------------------------------------
modify_topology() {
    log_info "Step 4: Modifying topology to include ligand parameters..."
    
    # Create Python script to modify topology
    cat > modify_topology.py << 'PYTHON_SCRIPT'
#!/usr/bin/env python3
"""Modify GROMACS topology file to include ligand topologies."""

import sys
import re

def main():
    if len(sys.argv) < 4:
        print("Usage: modify_topology.py topol.top output.top itp1:name1 [itp2:name2 ...]")
        sys.exit(1)
    
    input_top = sys.argv[1]
    output_top = sys.argv[2]
    ligands = []
    
    for arg in sys.argv[3:]:
        if ':' in arg:
            itp, name = arg.split(':')
            ligands.append({'itp': itp, 'name': name})
        else:
            print(f"Warning: Invalid ligand spec '{arg}', expected 'file.itp:RESNAME'")
    
    with open(input_top, 'r') as f:
        content = f.read()
    
    # Find where to insert ligand includes (after forcefield include)
    # Look for the line after #include "...ff.itp" or similar
    ff_pattern = r'(#include\s+["\'].*\.ff/.*["\'])'
    match = re.search(ff_pattern, content)
    
    if match:
        insert_pos = match.end()
        # Build include statements
        include_block = "\n\n; Include ligand topology\n"
        for lig in ligands:
            include_block += f'#include "{lig["itp"]}"\n'
        
        content = content[:insert_pos] + include_block + content[insert_pos:]
    else:
        # If no forcefield include found, add at the beginning after first #include
        first_include = content.find('#include')
        if first_include != -1:
            end_of_line = content.find('\n', first_include)
            include_block = "\n\n; Include ligand topology\n"
            for lig in ligands:
                include_block += f'#include "{lig["itp"]}"\n'
            content = content[:end_of_line+1] + include_block + content[end_of_line+1:]
    
    # Add ligand molecules to [ molecules ] section
    # Find the [ molecules ] section
    mol_pattern = r'\[\s*molecules\s*\]'
    mol_match = re.search(mol_pattern, content)
    
    if mol_match:
        # Find the end of the molecules section (end of file or next section)
        content_after = content[mol_match.end():]
        
        # Add ligand entries at the end
        ligand_entries = ""
        for lig in ligands:
            ligand_entries += f"{lig['name']}    1\n"
        
        # Find where to insert (at the very end of file)
        content = content.rstrip() + "\n" + ligand_entries
    
    with open(output_top, 'w') as f:
        f.write(content)
    
    print(f"Modified topology saved to {output_top}")
    print(f"Added {len(ligands)} ligand(s)")

if __name__ == "__main__":
    main()
PYTHON_SCRIPT
    
    # Build ligand specifications
    ligand_specs=""
    itp_array=($LIGAND_ITPS)
    name_array=($LIGAND_NAMES)
    
    for i in "${!itp_array[@]}"; do
        ligand_specs="$ligand_specs ${itp_array[$i]}:${name_array[$i]}"
    done
    
    python3 modify_topology.py topol.top topol_modified.top $ligand_specs
    
    # Replace original with modified
    mv topol_modified.top topol.top
    
    log_success "Topology modified to include ligand parameters"
    rm -f modify_topology.py
}

#-------------------------------------------------------------------------------
# Step 5: Define Simulation Box
#-------------------------------------------------------------------------------
define_box() {
    log_info "Step 5: Defining simulation box..."
    
    gmx editconf -f combo.gro -o box.gro -bt "$BOX_TYPE" -d "$BOX_DISTANCE" 2>&1 | tee editconf_box.log
    
    if [[ ! -f "box.gro" ]]; then
        log_error "Failed to create simulation box"
        exit 1
    fi
    
    log_success "Box defined: $BOX_TYPE, distance $BOX_DISTANCE nm"
}

#-------------------------------------------------------------------------------
# Step 6: Solvate System
#-------------------------------------------------------------------------------
solvate_system() {
    log_info "Step 6: Solvating system..."
    
    gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top 2>&1 | tee solvate.log
    
    if [[ ! -f "solv.gro" ]]; then
        log_error "Failed to solvate system"
        exit 1
    fi
    
    # Handle backup files created by GROMACS
    if [[ -f "#topol.top.1#" ]]; then
        mv "#topol.top.1#" topol_pre_solv.top
    fi
    
    # Backup current topology
    cp topol.top topol_solv.top
    
    log_success "System solvated successfully"
}

#-------------------------------------------------------------------------------
# Step 7: Add Ions
#-------------------------------------------------------------------------------
add_ions() {
    log_info "Step 7: Adding ions..."
    
    # Generate TPR for ion addition
    gmx grompp -f input/ions.mdp -c solv.gro -p topol_solv.top -o ions.tpr -maxwarn $MAXWARN_IONS 2>&1 | tee grompp_ions.log
    
    if [[ ! -f "ions.tpr" ]]; then
        log_error "Failed to generate ions.tpr"
        exit 1
    fi
    
    # Add ions (select SOL group, typically group 13)
    echo "SOL" | gmx genion -s ions.tpr -o ions.gro -p topol_solv.top -pname "$CATION" -nname "$ANION" -conc "$ION_CONC" -neutral 2>&1 | tee genion.log
    
    if [[ ! -f "ions.gro" ]]; then
        log_error "Failed to add ions"
        exit 1
    fi
    
    # Handle backup files and create final topology
    if [[ -f "#topol_solv.top.1#" ]]; then
        mv "#topol_solv.top.1#" topol_pre_ions.top
    fi
    
    cp topol_solv.top topol_ions.top
    
    log_success "Ions added: $CATION/$ANION at $ION_CONC M concentration"
}

#-------------------------------------------------------------------------------
# Step 8: Energy Minimization Setup
#-------------------------------------------------------------------------------
setup_minimization() {
    log_info "Step 8: Setting up energy minimization..."
    
    # Copy EM parameters
    cp input/em.mdp .
    
    # Generate TPR for minimization
    gmx grompp -f em.mdp -c ions.gro -p topol_ions.top -o em.tpr -maxwarn $MAXWARN_EM 2>&1 | tee grompp_em.log
    
    if [[ ! -f "em.tpr" ]]; then
        log_error "Failed to generate em.tpr"
        exit 1
    fi
    
    log_success "Energy minimization setup complete"
}

#-------------------------------------------------------------------------------
# Step 9: Create Index File
#-------------------------------------------------------------------------------
create_index() {
    log_info "Step 9: Creating index file..."
    
    # Create index file with standard groups
    echo "q" | gmx make_ndx -f ions.gro -o index.ndx 2>&1 | tee make_ndx.log
    
    if [[ ! -f "index.ndx" ]]; then
        log_error "Failed to create index file"
        exit 1
    fi
    
    log_success "Index file created"
}

#-------------------------------------------------------------------------------
# Step 10: Copy Force Field (if needed)
#-------------------------------------------------------------------------------
copy_forcefield() {
    if [[ -n "${FORCEFIELD_DIR:-}" ]]; then
        log_info "Copying forcefield directory..."
        cp -r "$FORCEFIELD_DIR" .
        log_success "Forcefield copied: $FORCEFIELD_DIR"
    else
        # Check if CHARMM36 is present
        if [[ -d "charmm36-jul2022.ff" ]]; then
            log_info "CHARMM36 forcefield already present"
        elif [[ -d "/usr/share/gromacs/top/charmm36-jul2022.ff" ]]; then
            cp -r /usr/share/gromacs/top/charmm36-jul2022.ff .
            log_success "Copied system CHARMM36 forcefield"
        else
            log_warning "No forcefield directory found - make sure it's in GMXLIB path"
        fi
    fi
}

#-------------------------------------------------------------------------------
# Main Execution
#-------------------------------------------------------------------------------
main() {
    echo "========================================"
    echo "GROMACS Automated System Preparation"
    echo "========================================"
    echo ""
    
    # Check arguments
    if [[ $# -lt 1 ]]; then
        usage
    fi
    
    # Parse configuration
    parse_config "$1"
    
    echo ""
    echo "Configuration:"
    echo "  Protein:      $PROTEIN_PDB"
    echo "  Ligands:      $LIGAND_PDBS"
    echo "  ITP files:    $LIGAND_ITPS"
    echo "  Forcefield:   $FORCEFIELD"
    echo "  Water model:  $WATER_MODEL"
    echo "  Box:          $BOX_TYPE, $BOX_DISTANCE nm"
    echo "  Ions:         $CATION/$ANION at $ION_CONC M"
    echo ""
    
    # Check all input files
    check_input_files
    
    # Run preparation steps
    copy_forcefield
    process_protein
    convert_ligands
    combine_structures
    modify_topology
    define_box
    solvate_system
    add_ions
    create_index
    setup_minimization
    
    echo ""
    echo "========================================"
    echo "SYSTEM PREPARATION COMPLETE"
    echo "========================================"
    echo ""
    echo "Generated files:"
    echo "  - combo.gro      : Combined protein-ligand structure"
    echo "  - box.gro        : System in simulation box"
    echo "  - solv.gro       : Solvated system"
    echo "  - ions.gro       : System with ions"
    echo "  - topol_ions.top : Final topology"
    echo "  - em.tpr         : Minimization run input"
    echo "  - index.ndx      : Index file"
    echo ""
    echo "To continue with energy minimization, run:"
    echo "  sbatch run_minimization.sh"
    echo ""
}

# Run main function
main "$@"
