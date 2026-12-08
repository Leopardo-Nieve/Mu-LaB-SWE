#!/usr/bin/bash
#SBATCH --time=01:00:00
#SBATCH --mem=180

PROJECT_NAME="MMS1Du1" # maximum 17? characters without underscores? (generates error with write(fpath,...) statement in write_csv

PARAM_FILE="./doc/parameters.cfg"
DATA_DIR="./data"
RESULTS_DIR="./results"
CONV_RESULTS_DIR="${RESULTS_DIR}/convergence"
REFINEMENTS=("$@")

if [ $# -eq 0 ]; then
    echo "Usage: $0 r1 [r2 ...]"
    exit 1
fi

EPSILON_REF="0.000001"      # 1e-6

# read a "key = value" entry from the parameter file, converting Fortran d-exponents to e
get_cfg() {
    sed -nE "s/^[[:space:]]*$1[[:space:]]*=[[:space:]]*([^[:space:]#]+).*/\1/p" "${PARAM_FILE}" \
        | head -n 1 | tr 'dD' 'eE'
}

DX_REF=$(get_cfg dx)
DT_REF=$(get_cfg dt)    # empty if dt is not in the cfg (see note below)

if [ -z "${DX_REF}" ]; then
    echo "ERROR: dx not found in ${PARAM_FILE}"
    exit 1
fi


# create directory for convergence data
mkdir -p "${CONV_RESULTS_DIR}"

# clean potentially existing files in directory for convergence data
rm -v "${CONV_RESULTS_DIR}"/*

# compile
echo "Compiling executable..."
make
echo "Executable compiled."

# replace project name
	sed -i "s/project_name = [a-zA-Z0-9]*/project_name = ${PROJECT_NAME}/g" "${PARAM_FILE}"

cp "${PARAM_FILE}" "${PARAM_FILE}.bak"

for r in "${REFINEMENTS[@]}"; do
    # dx for this refinement, used only for the output filename (same formatting as before)
    DX=$(python -c "print(f'{${DX_REF} / ${r}:.8f}')")

    # set refinement_ratio for the current run (the solver applies it internally)
    sed -i -E "s/^([[:space:]]*refinement_ratio[[:space:]]*=[[:space:]]*).*/\1${r}d0/" "${PARAM_FILE}"

    # execute program
    echo "Executing program for refinement r=${r} (dx = ${DX})."
    ./bin/main
    echo "Execution complete."

    # locate latest results
    LATEST_DIR=$(ls -t "${DATA_DIR}" 2>/dev/null | head -1)
    if [ -z "${LATEST_DIR}" ]; then
        echo "  ERROR: no directory found in ${DATA_DIR}/"
        exit 1
    fi
    LATEST_DIR=${DATA_DIR}/${LATEST_DIR}

    LATEST_CSV=$(ls -t "${LATEST_DIR}"/* 2>/dev/null | head -1)
    if [ -z "${LATEST_CSV}" ]; then
        echo "  ERROR: no CSV found in ${LATEST_DIR}/"
        exit 1
    fi

    # descriptive name to work with python plotting code (unchanged nomenclature)
    DEST_CSV="${CONV_RESULTS_DIR}/r${r}_dx${DX}.csv"

    # move results to convergence analysis
    mv "${LATEST_CSV}" "${DEST_CSV}"

    #debug
    echo ls ./results/convergence:
    ls ./results/convergence

    sleep 1 # ensures new directory name for quick simulations
done

mv "${PARAM_FILE}.bak" "${PARAM_FILE}"

# delete unnecessary files
echo "Cleaning repository..."
make clean
echo "Repository cleaned."

# plot convergence analysis
python3 bin/plot_convergence.py
