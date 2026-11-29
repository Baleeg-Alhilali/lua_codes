#!/bin/bash
#SBATCH --job-name=trans2n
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
#   UG4 [$HOME/UG4_promesh_ogrid]  NUMREFS [1]  ENDTIME [30 s]  DT [0.1 s]  OUTEVERY [10]
#   GRID [two-nephron shell10 mesh]  OUT [Results/<date>_transport_two_nephrons_r<N>]
#   MODULES [openmpi/4.1.4/gnu11.2.1]
set -euo pipefail

MODEL=${MODEL:-${SLURM_SUBMIT_DIR:-$(pwd)}}
UG4=${UG4:-$HOME/UG4_promesh_ogrid}
NUMREFS=${NUMREFS:-1}
ENDTIME=${ENDTIME:-30}
DT=${DT:-0.1}
OUTEVERY=${OUTEVERY:-10}
GRID=${GRID:-$MODEL/mesh_generation/meshes/2026-11-29_two_nephron_shell10/two_nephron_shell10.ugx}
OUT=${OUT:-$MODEL/Results/$(date +%F)_transport_two_nephrons_r${NUMREFS}}
NP=${SLURM_NTASKS:-32}

module load ${MODULES:-openmpi/4.1.4/gnu11.2.1}

SCRIPT=$MODEL/code/coupled/nephron_transport_two_nephrons.lua
[ -f "$SCRIPT" ] || { echo "missing $SCRIPT (submit from the Model root or set MODEL)"; exit 1; }
[ -f "$GRID" ] || { echo "missing grid $GRID"; exit 1; }
mkdir -p "$OUT"

echo "Two-nephron transport: r$NUMREFS, $NP ranks, 0-$ENDTIME s, dt $DT, output $OUT"
STATUS=0
mpirun -np "$NP" "$UG4/bin/ugshell" -ex "$SCRIPT" -numRefs "$NUMREFS" -grid "$GRID" \
    -endTime "$ENDTIME" -dt "$DT" -outputEverySteps "$OUTEVERY" \
    -output "$OUT/transport_r${NUMREFS}" > "$OUT/run_np${NP}_r${NUMREFS}.log" 2>&1 || STATUS=$?
grep -E "interface rows|Steady flow|TWO_NEPHRON_TRANSPORT|Maximum per-step|Positivity" \
    "$OUT/run_np${NP}_r${NUMREFS}.log" || true
echo "Log: $OUT/run_np${NP}_r${NUMREFS}.log"
exit $STATUS
