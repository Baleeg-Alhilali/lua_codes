# Two-nephron flow and transport setup for Ibex — 2026-11-29

Status: **mesh geometry pass r0–r2; scripts and Ibex jobs written, not yet run on the new
mesh.** No flow or transport result exists for this mesh yet. Simulations are run on KAUST
Ibex, not on the workstation.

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
- Solvers: no direct solver. Flow: BiCGStab + GMG (RAP, Uzawa line-GS/ILU), iterative
  BiCGStab/ILU coarse solve on level 0. Transport: BiCGStab + GMG (RAP, ILU, iterative
  coarse). Known limit (single fourth trace, 2026-11-26): at r2 the iterative coarse solve of
  the RAP flow operator did not reach 1e-10 in 2000 iterations; the two-nephron r2 flow may
  hit the same limit.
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
