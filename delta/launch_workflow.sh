#!/bin/bash

#===============================================================================
# GROMACS Complete Workflow Launcher - NCSA Delta Version
#===============================================================================
# This script launches the MD simulation workflow from any starting point:
#   1. prep     - Full system preparation (pdb2gmx → solvation → ions)
#   2. em       - Energy minimization (requires em.tpr)
#   3. nvt      - NVT equilibration (requires em.gro)
#   4. npt      - NPT equilibration (requires nvt.gro, nvt.cpt)
#   5. md       - Production MD (requires npt.gro)
#
# Usage: 
#   ./launch_workflow.sh config.txt           # Full workflow from preparation
#   ./launch_workflow.sh --start-from em      # Start from minimization
#   ./launch_workflow.sh --start-from nvt     # Start from NVT equilibration
#   ./launch_workflow.sh --start-from npt     # Start from NPT equilibration
#   ./launch_workflow.sh --start-from md      # Start from production MD
#===============================================================================

set -e

# Color output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
NC='\033[0m'

log_info() { echo -e "${BLUE}[INFO]${NC} $1"; }
log_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
log_warning() { echo -e "${YELLOW}[WARNING]${NC} $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $1"; }

#-------------------------------------------------------------------------------
# Usage Information
#-------------------------------------------------------------------------------
usage() {
    echo "Usage: $0 [OPTIONS] [config_file]"
    echo ""
    echo "Options:"
    echo "  --start-from STAGE    Start workflow from specified stage"
    echo "                        Stages: prep, em, nvt, npt, md"
    echo "  --help, -h            Show this help message"
    echo ""
    echo "Examples:"
    echo "  $0 config.txt                    # Full workflow from preparation"
    echo "  $0 --start-from em               # Start from energy minimization"
    echo "  $0 --start-from nvt              # Start from NVT equilibration"
    echo "  $0 --start-from npt              # Start from NPT equilibration"  
    echo "  $0 --start-from md               # Start from production MD"
    echo ""
    echo "Required files for each starting point:"
    echo "  prep : config.txt, protein PDB, ligand PDBs, ligand ITPs"
    echo "  em   : em.tpr, topol_ions.top, index.ndx"
    echo "  nvt  : em.gro, topol_ions.top, index.ndx, input/nvt.mdp"
    echo "  npt  : nvt.gro, nvt.cpt, topol_ions.top, index.ndx, input/npt.mdp"
    echo "  md   : npt.gro, topol_ions.top, index.ndx, input/md_300.mdp"
    echo ""
    exit 1
}

#-------------------------------------------------------------------------------
# Parse Arguments
#-------------------------------------------------------------------------------
START_FROM="prep"
CONFIG_FILE=""

while [[ $# -gt 0 ]]; do
    case $1 in
        --start-from)
            START_FROM="$2"
            shift 2
            ;;
        --help|-h)
            usage
            ;;
        *)
            CONFIG_FILE="$1"
            shift
            ;;
    esac
done

# Validate start stage
case $START_FROM in
    prep|em|nvt|npt|md)
        ;;
    *)
        log_error "Invalid stage: $START_FROM"
        log_info "Valid stages: prep, em, nvt, npt, md"
        exit 1
        ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Load GROMACS on the login node (prep stage runs pdb2gmx/grompp here)
for _e in "${DELTA_ENV:-}" "$PWD/delta_env.sh" "$SCRIPT_DIR/delta_env.sh" "$HOME/delta_env.sh"; do
    if [ -n "$_e" ] && [ -f "$_e" ]; then set +e; source "$_e"; set -e; break; fi
done

#-------------------------------------------------------------------------------
# Pre-flight Checks Based on Starting Point
#-------------------------------------------------------------------------------
echo ""
echo "========================================"
echo "GROMACS WORKFLOW LAUNCHER - NCSA DELTA"
echo "========================================"
echo ""
log_info "Starting from stage: $START_FROM"
echo ""

# Check GROMACS
if ! command -v gmx &> /dev/null; then
    log_error "GROMACS not found in PATH"
    echo ""
    echo "Please ensure GROMACS is in your PATH. Add to ~/.bashrc:"
    echo "  source delta_env.sh      (or: module load gromacs/2025.2)"
    exit 1
fi
log_success "GROMACS found: $(which gmx)"

# Stage-specific file checks
check_prep_files() {
    if [[ -z "$CONFIG_FILE" ]]; then
        log_error "Config file required for prep stage"
        usage
    fi
    if [[ ! -f "$CONFIG_FILE" ]]; then
        log_error "Config file not found: $CONFIG_FILE"
        exit 1
    fi
    log_success "Config file found: $CONFIG_FILE"
}

check_em_files() {
    local missing=()
    [[ ! -f "em.tpr" ]] && missing+=("em.tpr")
    [[ ! -f "topol_ions.top" ]] && missing+=("topol_ions.top")
    [[ ! -f "index.ndx" ]] && missing+=("index.ndx")
    
    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "Missing required files for EM stage:"
        for f in "${missing[@]}"; do
            echo "  - $f"
        done
        exit 1
    fi
    log_success "All EM input files found"
}

check_nvt_files() {
    local missing=()
    [[ ! -f "em.gro" ]] && missing+=("em.gro")
    [[ ! -f "topol_ions.top" ]] && missing+=("topol_ions.top")
    [[ ! -f "index.ndx" ]] && missing+=("index.ndx")
    [[ ! -f "input/nvt.mdp" ]] && missing+=("input/nvt.mdp")
    
    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "Missing required files for NVT stage:"
        for f in "${missing[@]}"; do
            echo "  - $f"
        done
        exit 1
    fi
    log_success "All NVT input files found"
}

check_npt_files() {
    local missing=()
    [[ ! -f "nvt.gro" ]] && missing+=("nvt.gro")
    [[ ! -f "nvt.cpt" ]] && missing+=("nvt.cpt")
    [[ ! -f "topol_ions.top" ]] && missing+=("topol_ions.top")
    [[ ! -f "index.ndx" ]] && missing+=("index.ndx")
    [[ ! -f "input/npt.mdp" ]] && missing+=("input/npt.mdp")
    
    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "Missing required files for NPT stage:"
        for f in "${missing[@]}"; do
            echo "  - $f"
        done
        exit 1
    fi
    log_success "All NPT input files found"
}

check_md_files() {
    local missing=()
    [[ ! -f "npt.gro" ]] && missing+=("npt.gro")
    [[ ! -f "topol_ions.top" ]] && missing+=("topol_ions.top")
    [[ ! -f "index.ndx" ]] && missing+=("index.ndx")
    [[ ! -f "input/md_300.mdp" ]] && missing+=("input/md_300.mdp")
    
    if [[ ${#missing[@]} -gt 0 ]]; then
        log_error "Missing required files for MD stage:"
        for f in "${missing[@]}"; do
            echo "  - $f"
        done
        exit 1
    fi
    log_success "All MD input files found"
}

#-------------------------------------------------------------------------------
# Copy Required Scripts
#-------------------------------------------------------------------------------
copy_scripts() {
    local scripts=("$@")
    log_info "Ensuring required scripts are in working directory..."
    
    for script in "${scripts[@]}"; do
        if [[ -f "$SCRIPT_DIR/$script" ]] && [[ "$SCRIPT_DIR" != "$(pwd)" ]]; then
            cp "$SCRIPT_DIR/$script" .
            chmod +x "$script"
        elif [[ ! -f "$script" ]]; then
            log_error "Required script not found: $script"
            exit 1
        fi
    done
    log_success "All required scripts ready"
}

#-------------------------------------------------------------------------------
# Stage Execution Functions
#-------------------------------------------------------------------------------
run_prep() {
    log_info "Running full system preparation..."
    
    copy_scripts "delta_env.sh" "run_minimization.sh" \
                 "prep_nvt_with_input.sh" "nvt_auto_fixed.sh" \
                 "prep_npt_with_input.sh" "npt_auto_fixed.sh" \
                 "prep_md_with_input.sh" "md_auto_fixed.sh"
    
    # Check/copy input directory
    if [[ ! -d "input" ]]; then
        if [[ -d "$SCRIPT_DIR/input" ]]; then
            cp -r "$SCRIPT_DIR/input" .
            log_success "Copied template MDP files to input/"
        else
            log_error "input/ directory not found"
            exit 1
        fi
    fi
    
    if [[ -f "./gromacs_auto_setup.sh" ]]; then
        ./gromacs_auto_setup.sh "$CONFIG_FILE"
    elif [[ -f "$SCRIPT_DIR/gromacs_auto_setup.sh" ]]; then
        "$SCRIPT_DIR/gromacs_auto_setup.sh" "$CONFIG_FILE"
    else
        log_error "gromacs_auto_setup.sh not found"
        exit 1
    fi
    
    if [[ ! -f "em.tpr" ]]; then
        log_error "System preparation failed - em.tpr not generated"
        exit 1
    fi
    
    log_success "System preparation complete"
    run_em
}

run_em() {
    log_info "Submitting energy minimization job..."
    
    copy_scripts "delta_env.sh" "run_minimization.sh" \
                 "prep_nvt_with_input.sh" "nvt_auto_fixed.sh" \
                 "prep_npt_with_input.sh" "npt_auto_fixed.sh" \
                 "prep_md_with_input.sh" "md_auto_fixed.sh"
    
    EM_JOB_ID=$(sbatch run_minimization.sh | awk '{print $4}')
    
    if [[ -z "$EM_JOB_ID" ]]; then
        log_error "Failed to submit minimization job"
        exit 1
    fi
    
    log_success "Energy minimization job submitted: $EM_JOB_ID"
    echo ""
    echo "Workflow chain initiated from EM stage."
    echo "Subsequent jobs will be submitted automatically."
    
    FIRST_JOB_ID="$EM_JOB_ID"
}

run_nvt() {
    log_info "Submitting NVT preparation job..."
    
    copy_scripts "delta_env.sh" "prep_nvt_with_input.sh" "nvt_auto_fixed.sh" \
                 "prep_npt_with_input.sh" "npt_auto_fixed.sh" \
                 "prep_md_with_input.sh" "md_auto_fixed.sh"
    
    NVT_PREP_JOB_ID=$(sbatch prep_nvt_with_input.sh | awk '{print $4}')
    
    if [[ -z "$NVT_PREP_JOB_ID" ]]; then
        log_error "Failed to submit NVT preparation job"
        exit 1
    fi
    
    log_success "NVT preparation job submitted: $NVT_PREP_JOB_ID"
    echo ""
    echo "Workflow chain initiated from NVT stage."
    echo "Subsequent jobs will be submitted automatically."
    
    FIRST_JOB_ID="$NVT_PREP_JOB_ID"
}

run_npt() {
    log_info "Submitting NPT preparation job..."
    
    copy_scripts "delta_env.sh" "prep_npt_with_input.sh" "npt_auto_fixed.sh" \
                 "prep_md_with_input.sh" "md_auto_fixed.sh"
    
    NPT_PREP_JOB_ID=$(sbatch prep_npt_with_input.sh | awk '{print $4}')
    
    if [[ -z "$NPT_PREP_JOB_ID" ]]; then
        log_error "Failed to submit NPT preparation job"
        exit 1
    fi
    
    log_success "NPT preparation job submitted: $NPT_PREP_JOB_ID"
    echo ""
    echo "Workflow chain initiated from NPT stage."
    echo "Subsequent jobs will be submitted automatically."
    
    FIRST_JOB_ID="$NPT_PREP_JOB_ID"
}

run_md() {
    log_info "Submitting production MD preparation job..."
    
    copy_scripts "delta_env.sh" "prep_md_with_input.sh" "md_auto_fixed.sh"
    
    MD_PREP_JOB_ID=$(sbatch prep_md_with_input.sh | awk '{print $4}')
    
    if [[ -z "$MD_PREP_JOB_ID" ]]; then
        log_error "Failed to submit MD preparation job"
        exit 1
    fi
    
    log_success "Production MD preparation job submitted: $MD_PREP_JOB_ID"
    echo ""
    echo "Production MD jobs will be submitted automatically."
    
    FIRST_JOB_ID="$MD_PREP_JOB_ID"
}

#-------------------------------------------------------------------------------
# Main Execution
#-------------------------------------------------------------------------------

# Perform checks based on starting point
case $START_FROM in
    prep)
        check_prep_files
        ;;
    em)
        check_em_files
        ;;
    nvt)
        check_nvt_files
        ;;
    npt)
        check_npt_files
        ;;
    md)
        check_md_files
        ;;
esac

echo ""
echo "========================================"
echo "STARTING WORKFLOW"
echo "========================================"
echo ""

# Execute from the appropriate stage
case $START_FROM in
    prep)
        run_prep
        ;;
    em)
        run_em
        ;;
    nvt)
        run_nvt
        ;;
    npt)
        run_npt
        ;;
    md)
        run_md
        ;;
esac

#-------------------------------------------------------------------------------
# Summary
#-------------------------------------------------------------------------------
echo ""
echo "========================================"
echo "WORKFLOW SUBMITTED SUCCESSFULLY"
echo "========================================"
echo ""
echo "Starting stage: $START_FROM"
echo "First job ID: $FIRST_JOB_ID"
echo ""

case $START_FROM in
    prep|em)
        echo "Job chain:"
        echo "  1. Energy Minimization (GPU)"
        echo "  2. NVT Preparation → NVT Equilibration (GPU)"
        echo "  3. NPT Preparation → NPT Equilibration (GPU)"
        echo "  4. Production MD Preparation → Production MD x3 replicas (GPU)"
        ;;
    nvt)
        echo "Job chain:"
        echo "  1. NVT Preparation → NVT Equilibration (GPU)"
        echo "  2. NPT Preparation → NPT Equilibration (GPU)"
        echo "  3. Production MD Preparation → Production MD x3 replicas (GPU)"
        ;;
    npt)
        echo "Job chain:"
        echo "  1. NPT Preparation → NPT Equilibration (GPU)"
        echo "  2. Production MD Preparation → Production MD x3 replicas (GPU)"
        ;;
    md)
        echo "Job chain:"
        echo "  1. Production MD Preparation → Production MD x3 replicas (GPU)"
        ;;
esac

echo ""
echo "All jobs will use GPU acceleration on NCSA Delta (gpuA40x4)"
echo ""
echo "Monitor progress:"
echo "  squeue -u \$USER"
echo "  tail -f *.out"
echo ""
echo "========================================"
