# Two-nephron flow and transport setup for Ibex — 2026-11-29

Status: **mesh geometry pass r0–r2; two-nephron flow solved at r1 (Ibex, Mac) and r2
(Mac, V(4,4)) with exact assembled interface conservation; OuterWall not yet calibrated;
transport not yet run.** Not mesh-converged (two levels only). See the last section for
the coarse-solve fix and `-baseSolver`.

## Mesh

`mesh_generation/meshes/2026-11-29_two_nephron_shell10/two_nephron_shell10.ugx`: third
(nephron 1) and fourth (nephron 2) traces in one shared Inter, with the settings of the
2026-11-26 single-trace best mesh (10 um hex Inter shell of two 5 um layers, anisotropy
1.5, radius 10 um, membrane 10 um, ogrid 12, BoxRefs 3, padding 200 um). 159,371 coarse
volumes; r1 1,285,144; r2 10,342,208. Generator validation PASS r0–r2; checker mode 2: 0
inverted cells. Trace repair, commands and quality numbers: that folder's README.

Terminals (Inlet_i/Outlet_i vertex centroids, rechecked from the UGX):

| | Centre (mm) | Wall | Inlet direction |
|---|---|---|---|
| Inlet_1 | 0.062917, 0.474440, 0.180885 | x-min | (+1, 0, 0) |
| Outlet_1 | 0.651673, -0.126139, 0.180885 | y-min | |
| Inlet_2 | 0.544626, 0.474440, 0.533912 | z-max | (0, 0, -1) |
| Outlet_2 | 0.544626, -0.126139, 0.259336 | y-min | |

Nephron 2 enters at z-max (y-max in the 2026-11-25 joint mesh). Lumen paths 1894 um and
1800 um.

Generation notes: the joint coil repair needs `--margin 0.06 --max-stages 16` (it stalled at
min bend radius 54.75 um with the default margin 0.03). The terminal extension fails at
padding 100 and 150 um with the final mesh options. A first attempt with a pass-1 run at a
different `-BoxRefs` moved all terminals 29–34 um sideways in the final run and crashed
TetGen; pass 1 and the final run must use identical `-BoxRefs` and padding
(`mesh_generation/tools/rod_repair_joint_workflow.sh` comment updated, and it now accepts
`INTER_OPTS` for the shell like the single-trace workflow).

## Scripts

- `code/flow/nephron_flow_two_nephrons.lua`: standalone steady Stokes–Darcy flow (Stokes
  FV1, Darcy FE), physics of `nephron_flow_joint_pad100.lua`, solver options of
  `nephron_flow_fourth_pad100.lua` (`-preSmooth`, `-postSmooth`, `-cycle`, `-linSolver`,
  `-gmresRestart`). New: one `PressureTraceConstraint` per nephron, so each nephron reports
  its own assembled transmembrane water flux (Darcy row) and interface mismatch. Output:
  Lumen, Membrane, Inter `.pvtu`.
- `code/coupled/nephron_transport_two_nephrons.lua`: standalone quasi-steady flow plus Na,
  K, Cl, urea transport. Physics, solutes, Na/K pump, solvent drag and block solver
  (flow block, then transport block, per backward-Euler step) copied from
  `code/coupled/nephron_flow_transport_standalone.lua`, restyled to the code-style layout
  (parameters grouped by kind, no asserts). One field per solute and compartment: the lumen
  and cell fields cover both nephrons' disjoint subsets, and the shared Inter has a single
  Na, K, Cl and urea field that both nephrons exchange with. Mass balance is checked on the
  totals each step; reabsorption (water and solutes, pmol) is reported per nephron plus the
  shared-Inter bath flux, in the log and `<output>_reabsorption.csv`.
- Solvers: flow BiCGStab + GMG (RAP, Uzawa line-GS/ILU), iterative BiCGStab/ILUT(1e-4)
  coarse solve on level 0 by default (`-baseSolver superlu` is a temporary opt-in, see
  below). Transport block: BiCGStab + GMG (RAP, ILU, iterative BiCGStab/ILU coarse).
- Validation: on the old 2026-11-25 joint mesh at r0 (8 ranks, then with SuperLU coarse),
  the per-nephron constraints reproduced the earlier total exactly (8.4289 % of 2Q) and split
  it into 8.5560 % / 8.3019 %; pressure drops 1.7946e5 / 1.6497e5 as before. Both scripts
  pass a Lua syntax check. The transport script and the iterative flow coarse solve have not
  run on the new mesh.

## Ibex jobs (submit from the Model root)

1. OuterWall calibration, `code/flow/ibex_calibrate_outer_pressure_two_nephrons.sh`.
   Net reabsorption is linear in the OuterWall pressure; two flow solves (P1 = 6.132812e5,
   P2 = 1.5e6 mm^2/s^2) give the line, P* hits `TARGET` percent of 2Q (default 10 %, the
   one-nephron transport value), and a third solve at P* checks it. Defaults r2, 32 ranks;
   overrides `UG4`, `NUMREFS`, `TARGET`, `P1`, `P2`, `GRID`, `OUT`, `MODULES`. Writes
   `Results/<date>_outer_calibration_two_nephrons/calibration.txt`. Then set P* as
   `outerKinematicPressure` in both two-nephron scripts (both still use 613 Pa).
2. Transport, `code/coupled/ibex_transport_two_nephrons.sh`. Defaults r1, 32 ranks, 0–30 s,
   dt 0.1 s, output every 10 steps; overrides `NUMREFS`, `ENDTIME`, `DT`, `OUTEVERY`, `UG4`,
   `GRID`, `OUT`, `MODULES`. Output in `Results/<date>_transport_two_nephrons_r<N>/`.

Both jobs assume UG4 at `$HOME/UG4_promesh_ogrid` and module `openmpi/4.1.4/gnu11.2.1`
(ug4_build_overlay MANIFEST, Linux/Ibex section).

## To record after the Ibex runs

Calibrated pressure and per-nephron reabsorption; flow iterations and true component
defects per level; per-nephron interface mismatch; transport iterations per step, maximum
mass-balance error, positivity; output paths.

## Ibex runs, `-baseSolver` option and iterative coarse-solve fix (2026-11-29, later)

### Ibex results with the original ILU coarse solve (user runs, development 788566b)

- r1, 32 ranks, defaults: 44 iterations, average reduction 5.877128e-01, 6.6 min.
  Nephron 1 reabsorbed 4.709827e-05 mm^3/s (9.4197 % of Q), outlet 4.567935e-04, drop
  2.271143e5; nephron 2 4.274280e-05 (8.5486 %), outlet 4.611490e-04, drop 2.181274e5;
  total 8.9841 % of 2Q; closure -0.7784 % for both nephrons.
- r2, 64 ranks, V(4,4): outer BiCGStab converging (6.548e1 -> 1.705e-2 in 16 iterations),
  then "Base solver on base level 0 failed" in iteration 17 -> MPI_ABORT.

### Diagnosis: a weak coarse solver at its iteration cap, not a tolerance floor

Per-call logging of the coarse BiCGStab (diagnostic copies in the session scratchpad, 8
ranks on the Mac):

| Case | coarse steps per call (min / median / max) | outer its | end of the late calls |
|---|---|---|---|
| single trace r1, ILU | ~180 / ~210 / 241 | 45 | absolute 1e-14 reached |
| single trace r1, ILU, 32 and 64 ranks | 183 / 212 / 241, 173 / 217 / 249 | 44, 44 | same |
| single trace r2, ILU | 357 / 435 / 733 | 87 | absolute 1e-14 reached |
| two nephrons r1, ILU | 282 / 675 / 907 | 43 | absolute 1e-14 reached |
| two nephrons r2 V(4,4), ILU | 1173 / 1437 / **1849** (cap 2000) | 43 | absolute 1e-14 reached |

- No floor: in every call the defect keeps falling until it meets the absolute 1e-14
  criterion (late calls) or the 1e-10 reduction (early calls); no call stagnates.
- The number of steps grows with refinement because with `rap = true` the level-0 operator
  is the Galerkin product of the finest level (single trace: 210 -> 435 steps r1 -> r2), and
  the two-nephron coarse operator is harder than the single-trace one (907 vs 241 at r1).
  At two-nephron r2 the worst call needed 1849 of the 2000 allowed steps on 8 ranks (call
  13, i.e. outer iteration ~13); with the different 64-rank partition on Ibex a call in
  iteration 17 exceeded the cap. The rank count itself does not matter (the coarse step
  counts at 8, 32 and 64 ranks are the same).
- The single-trace r2 failure recorded on 2026-11-26 did not reproduce: with the current
  build (after the 2026-11-28 uninitialised-member fixes) single-trace r2 converges with the
  ILU coarse solve in 87 iterations, 284 s, with the Ibex SuperLU fluxes.

### Fix: ILUT(1e-4) as coarse preconditioner

Two-nephron r1, 8 ranks, coarse BiCGStab with:

| Coarse preconditioner | steps per call (min / median / max) | outer its | solver time |
|---|---|---|---|
| ILU (old default) | 282 / 675 / 907 | 43 | 237 s |
| ILUT 1e-4 | 125 / 223 / 239 | 43 | 155 s |
| ILUT 1e-5 | 90 / 167 / 179 | 43 | 220 s |
| ILUT 1e-6 | 52 / 83 / 85 | 43 | 300 s |

ILUT(1e-4) is the new "iterative" default (`ILUT(1.0e-4)` object, no reordering; the
coarse convergence check is unchanged: 2000 iterations, absolute 1e-14, reduction 1e-10).
Tighter thresholds need fewer steps but cost more in the factorization. The outer
iteration counts are unchanged, so the coarse solve stays accurate enough for the
non-flexible outer BiCGStab.

### `-baseSolver` option (both two-nephron scripts, flow block only)

`-baseSolver iterative` (default; BiCGStab + ILUT(1e-4) on level 0) or `-baseSolver superlu`
(temporary opt-in: SuperLU on level 0, `gatheredBaseSolverIfAmbiguous = true`). The choice is
printed in the solver line. The transport block keeps its own iterative ILU coarse solve.

### Ibex job scripts

`UG4` defaults to `$UG4_ROOT` (else `$HOME/UG4_promesh_ogrid`); `~/ug4_env.sh` is sourced
when present (otherwise `module load`); `OUT` defaults to
`/ibex/user/$USER/runs/<date>_<name>` when that directory exists; `#SBATCH --nodes=1`;
`EXTRA` is appended to every ugshell call and echoed; ranks are launched with
`srun --kill-on-bad-exit=1 -n <ntasks>` inside SLURM (`LAUNCH` overrides, e.g.
`LAUNCH="mpirun -np 64"` if srun cannot start the Open MPI build). `bash -n` passes for both.

### Tests (Mac, 8 ranks unless noted; outputs in the session scratchpad, deleted)

| Test | Result |
|---|---|
| T1 single trace serial r1, defaults (`nephron_flow_fourth_pad100.lua`, unchanged) | 42 its, 5.739063e-01; Apical Stokes 8.997234e-06, Darcy -4.455976e-05; inlet pressure 2.840451029987e+06 (exact) |
| T2 two nephrons r1, defaults (ILUT coarse), 32 ranks | 44 its, 5.876738e-01 (Ibex ILU 5.877128e-01); nephron 1 9.4197 %, nephron 2 8.5486 %, total 8.9841 % of 2Q, closure -0.7784 %; per-nephron reabsorbed/outlet identical to all printed digits; 157 s |
| T3 two nephrons r1, `-baseSolver superlu` | 44 its, 5.860260e-01; fluxes identical to T2 to all printed digits; 25 s |
| T4 single trace r2, ILUT coarse | 84 its; coarse steps 73 / 83 / 89; Stokes 2.919770e-05, Darcy -4.702376e-05 (= Ibex SuperLU); interface rows +-5.001966e-05; 195 s (ILU coarse: 87 its, 284 s) |
| T4b two nephrons r2, V(4,4), ILUT coarse (the Ibex failure case) | converged, 46 its; coarse steps 179 / 193 / 233; nephron 1 9.3725 %, nephron 2 8.5073 %, total 8.9399 % of 2Q, closure -0.2011 %; final true defect 3.2e-9; interface mismatch <= 2.5e-7 %; 987 s (ILU coarse on the Mac: 43 its, 1243 s, coarse max 1849 steps) |
| T5 `bash -n` on both job scripts | pass |

Two-nephron r1 -> r2 (V(4,4)): total reabsorption 8.9841 -> 8.9399 % of 2Q (0.5 %), pressure
drop nephron 1 2.271143e5 -> 2.282189e5 (0.5 %), nephron 2 2.181274e5 -> 2.184677e5
(0.2 %); two levels only, so no convergence claim. The SuperLU coarse solve is about 6x faster
at r1 here; the iterative default is the scalable path.
