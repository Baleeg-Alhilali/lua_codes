#!/bin/bash
#SBATCH --job-name=trans2n
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=24:00:00
#SBATCH --output=trans2n_%j.log
#
# Two-nephron flow + transport (code/coupled/nephron_transport_two_nephrons.lua) on Ibex.
# Run the OuterWall calibration first
# (code/flow/ibex_calibrate_outer_pressure_two_nephrons.sh) and set its P* in the script.
#
# Submit from the Model root:
#   sbatch code/coupled/ibex_transport_two_nephrons.sh
#   NUMREFS=2 sbatch --ntasks=64 code/coupled/ibex_transport_two_nephrons.sh
# Environment overrides (defaults in brackets):
#   UG4 [$UG4_ROOT, else $HOME/UG4_promesh_ogrid]  NUMREFS [1]  ENDTIME [30 s]  DT [0.1 s]
#   OUTEVERY [10]  GRID [two-nephron shell10 mesh]
#   OUT [/ibex/user/$USER/runs/<date>_transport_two_nephrons_r<N> if /ibex/user/$USER
#        exists, else Results/<date>_transport_two_nephrons_r<N>]
#   EXTRA [""] options appended to the ugshell call, e.g. EXTRA="-baseSolver superlu"
#   LAUNCH [srun --kill-on-bad-exit=1 -n <ntasks>; mpirun outside SLURM]
#   MODULES [openmpi/4.1.4/gnu11.2.1], used only without ~/ug4_env.sh
set -euo pipefail

MODEL=${MODEL:-${SLURM_SUBMIT_DIR:-$(pwd)}}
NUMREFS=${NUMREFS:-1}
ENDTIME=${ENDTIME:-30}
DT=${DT:-0.1}
OUTEVERY=${OUTEVERY:-10}
GRID=${GRID:-$MODEL/mesh_generation/meshes/2026-11-29_two_nephron_shell10/two_nephron_shell10.ugx}
if [ -z "${OUT:-}" ]; then
    if [ -d "/ibex/user/${USER:-}" ]; then
        OUT=/ibex/user/$USER/runs/$(date +%F)_transport_two_nephrons_r${NUMREFS}
    else
        OUT=$MODEL/Results/$(date +%F)_transport_two_nephrons_r${NUMREFS}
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

SCRIPT=$MODEL/code/coupled/nephron_transport_two_nephrons.lua
[ -f "$SCRIPT" ] || { echo "missing $SCRIPT (submit from the Model root or set MODEL)"; exit 1; }
[ -f "$GRID" ] || { echo "missing grid $GRID"; exit 1; }
mkdir -p "$OUT"

echo "Two-nephron transport: r$NUMREFS, $NP ranks, 0-$ENDTIME s, dt $DT, output $OUT"
echo "UG4: $UG4; launch: $LAUNCH; EXTRA: ${EXTRA:-(none)}"
STATUS=0
# shellcheck disable=SC2086
$LAUNCH "$UG4/bin/ugshell" -ex "$SCRIPT" -numRefs "$NUMREFS" -grid "$GRID" \
    -endTime "$ENDTIME" -dt "$DT" -outputEverySteps "$OUTEVERY" \
    -output "$OUT/transport_r${NUMREFS}" $EXTRA > "$OUT/run_np${NP}_r${NUMREFS}.log" 2>&1 || STATUS=$?
grep -E "interface rows|Steady flow|TWO_NEPHRON_TRANSPORT|Maximum per-step|Positivity" \
    "$OUT/run_np${NP}_r${NUMREFS}.log" || true
echo "Log: $OUT/run_np${NP}_r${NUMREFS}.log"
exit $STATUS
