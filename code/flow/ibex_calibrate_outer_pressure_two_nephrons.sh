#!/bin/bash
#SBATCH --job-name=calib2n
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --output=calib2n_%j.log
#
# OuterWall pressure calibration for code/flow/nephron_flow_two_nephrons.lua (Ibex).
#
# Net transmembrane reabsorption is linear in the OuterWall pressure (steady Stokes-Darcy
# is linear; docs/FOURTH_TRACE_FULL_FLOW_2026-11-24.md). Two flow solves at P1 and P2
# give the line; P* = P1 + (TARGET - R1) (P2 - P1) / (R2 - R1) hits TARGET percent of
# the total inflow 2Q; a third solve at P* checks it and keeps its VTK output.
#
# Submit from the Model root:
#   sbatch code/flow/ibex_calibrate_outer_pressure_two_nephrons.sh
# Environment overrides (defaults in brackets):
#   UG4 [$UG4_ROOT, else $HOME/UG4_promesh_ogrid]  NUMREFS [2]  TARGET [10, percent of 2Q]
#   P1 [6.132812e5]  P2 [1.5e6] (mm^2/s^2)  GRID [two-nephron shell10 mesh]
#   OUT [/ibex/user/$USER/runs/<date>_outer_calibration_two_nephrons if /ibex/user/$USER
#        exists, else Results/<date>_outer_calibration_two_nephrons]
#   EXTRA [""] options appended to every ugshell call, e.g.
#        EXTRA="-preSmooth 4 -postSmooth 4 -baseSolver superlu"
#   LAUNCH [srun --kill-on-bad-exit=1 -n <ntasks>; mpirun outside SLURM]
#   MODULES [openmpi/4.1.4/gnu11.2.1], used only without ~/ug4_env.sh
# Then copy P* into outerKinematicPressure of both two-nephron scripts.
set -euo pipefail

MODEL=${MODEL:-${SLURM_SUBMIT_DIR:-$(pwd)}}
NUMREFS=${NUMREFS:-2}
TARGET=${TARGET:-10}
P1=${P1:-6.132812e5}
P2=${P2:-1.5e6}
GRID=${GRID:-$MODEL/mesh_generation/meshes/2026-11-29_two_nephron_shell10/two_nephron_shell10.ugx}
if [ -z "${OUT:-}" ]; then
    if [ -d "/ibex/user/${USER:-}" ]; then
        OUT=/ibex/user/$USER/runs/$(date +%F)_outer_calibration_two_nephrons
    else
        OUT=$MODEL/Results/$(date +%F)_outer_calibration_two_nephrons
    fi
fi
NP=${SLURM_NTASKS:-32}

# Environment: ~/ug4_env.sh (Ibex: cmake + openmpi, exports UG4_ROOT) or a module load
if [ -f "$HOME/ug4_env.sh" ]; then
    set +u
    # shellcheck disable=SC1091
    source "$HOME/ug4_env.sh"
    set -u
else
    module load ${MODULES:-openmpi/4.1.4/gnu11.2.1}
fi
UG4=${UG4:-${UG4_ROOT:-$HOME/UG4_promesh_ogrid}}
EXTRA=${EXTRA:-}
# srun kills every rank when one fails (mpirun can leave ranks hung); LAUNCH overrides
if [ -z "${LAUNCH:-}" ]; then
    if [ -n "${SLURM_JOB_ID:-}" ] && command -v srun > /dev/null; then
        LAUNCH="srun --kill-on-bad-exit=1 -n $NP"
    else
        LAUNCH="mpirun -np $NP"
    fi
fi

SRC=$MODEL/code/flow/nephron_flow_two_nephrons.lua
[ -f "$SRC" ] || { echo "missing $SRC (submit from the Model root or set MODEL)"; exit 1; }
[ -f "$GRID" ] || { echo "missing grid $GRID"; exit 1; }
WORK=$OUT/scripts/code/flow
mkdir -p "$WORK"

# run <pressure> <tag>: flow solve with outerKinematicPressure = <pressure>; prints the
# total reabsorbed percent of 2Q
run() {
    local p=$1 tag=$2
    sed "s/^outerKinematicPressure  = [-0-9.eE+]*/outerKinematicPressure  = $p/" "$SRC" > "$WORK/flow_$tag.lua"
    grep -q "^outerKinematicPressure  = $p " "$WORK/flow_$tag.lua" \
        || { echo "could not set the OuterWall pressure in $WORK/flow_$tag.lua" >&2; exit 1; }
    mkdir -p "$OUT/$tag"
    # shellcheck disable=SC2086
    $LAUNCH "$UG4/bin/ugshell" -ex "$WORK/flow_$tag.lua" -numRefs "$NUMREFS" \
        -grid "$GRID" -output "$OUT/$tag/flow_r${NUMREFS}" $EXTRA > "$OUT/$tag.log" 2>&1 \
        || { echo "flow run $tag failed, see $OUT/$tag.log" >&2; exit 1; }
    grep -q "^Done" "$OUT/$tag.log" || { echo "flow run $tag incomplete, see $OUT/$tag.log" >&2; exit 1; }
    sed -n 's/^Total:.*reabsorbed=[^(]*(\([-0-9.eE+]*\)% of 2Q).*/\1/p' "$OUT/$tag.log"
}

echo "Calibration: r$NUMREFS, $NP ranks, target $TARGET % of 2Q, grid $GRID"
echo "UG4: $UG4; launch: $LAUNCH; EXTRA: ${EXTRA:-(none)}; output: $OUT"
R1=$(run "$P1" p1)
echo "P1 = $P1 mm^2/s^2 -> reabsorbed $R1 %"
R2=$(run "$P2" p2)
echo "P2 = $P2 mm^2/s^2 -> reabsorbed $R2 %"
PSTAR=$(awk -v p1="$P1" -v p2="$P2" -v r1="$R1" -v r2="$R2" -v t="$TARGET" \
    'BEGIN { printf "%.6e", p1 + (t - r1) * (p2 - p1) / (r2 - r1) }')
echo "P* = $PSTAR mm^2/s^2 (linear interpolation)"
RSTAR=$(run "$PSTAR" calibrated)
rm -rf "$OUT/p1" "$OUT/p2"

{
    echo "OuterWall calibration, two nephrons, $(date)"
    echo "grid: $GRID"
    echo "numRefs: $NUMREFS, ranks: $NP, target: $TARGET % of 2Q, EXTRA: ${EXTRA:-(none)}"
    echo "P1 = $P1 -> $R1 %"
    echo "P2 = $P2 -> $R2 %"
    echo "P* = $PSTAR mm^2/s^2 -> $RSTAR % (check run, output in $OUT/calibrated)"
    grep -E "^Nephron|^Total|True component defects \(final\)" "$OUT/calibrated.log"
} | tee "$OUT/calibration.txt"
echo "Set outerKinematicPressure = $PSTAR in code/flow/nephron_flow_two_nephrons.lua and"
echo "code/coupled/nephron_transport_two_nephrons.lua"
