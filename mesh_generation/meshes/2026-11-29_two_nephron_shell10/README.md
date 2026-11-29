# Third + fourth traces in one shared Inter, 10 um hex shell (2026-11-29)

`two_nephron_shell10.ugx`: coarse projector-backed two-nephron mesh with the settings of
`2026-11-26_fourth_best_mesh`. Load it and refine in memory (global conforming refinement);
do not use a flat refined file as GMG input. Geometry pass r0-r2 only: no flow or transport
solve yet.

- Nephron 1 = third trace (`3rd_trace_243.swc`), nephron 2 = fourth trace (`4th_trace_167.swc`).
- Subsets `Lumen_i, Membrane_i, Apical_i, Basolateral_i, Inlet_i, Outlet_i, TripleJunction_i,
  MembraneWall_i` (i = 1, 2); shared `Inter`, `OuterWall`.
- 50,484 vertices, 159,371 coarse volumes; r1 1,285,144; r2 10,342,208.
- Lumen radius 10 um, membrane 10 um, 10 um hex Inter shell of 2 layers (5 um each) at full
  thickness everywhere (0 curvature-limited stations), ogrid 12, BoxRefs 3, anisotropy 1.5,
  padding 200 um.
- OuterWall box (mm): x 0.062917-0.919289, y -0.126139-0.747430, z -0.093692-0.533912.

## Terminals (vertex centroids of the subsets, mm)

The direction is the inward unit normal of the OuterWall plane. Every tail is a straight
wall-normal segment, so it is also the lumen axis at the terminal.

| Subset | Centroid x, y, z (mm) | Plane | Direction into the domain |
|---|---|---|---|
| Inlet_1 | 0.062917, 0.474440, 0.180885 | xmin | (+1, 0, 0) |
| Outlet_1 | 0.651673, -0.126139, 0.180885 | ymin | flow leaves along (0, -1, 0) |
| Inlet_2 | 0.544626, 0.474440, 0.533912 | zmax | (0, 0, -1) |
| Outlet_2 | 0.544626, -0.126139, 0.259336 | ymin | flow leaves along (0, -1, 0) |

These differ from the 2026-11-25 joint mesh: nephron 2 now enters at zmax (ymax in that mesh), and
the padding is 200 instead of 100. The Inlet/Outlet subset vertices are the inner lumen
vertices (up to the 5 um support ring); the 10 um rim belongs to the `TripleJunction_i`
edges. Use the centroid as the centre and 10 um as the lumen radius.

## Trace and pipeline

1. Joint coil repair, free ends (`repair_trace_rod.py`, from the flow session):
   `--min-curvature-radius 55 --clearance 75 --inter-shell 10 --ramp-steps 24
   --lbfgs-iters 1000 --w-length 1e5 --margin 0.06 --max-stages 16` ->
   `two_nephron_shell10_coil_1.swc`, `_coil_2.swc` (minR 56.3, cross-trace 78.8 um).
2. Pass 1 extension to the OuterWall with **the same mesh options as the final run**
   (`-BoxRefs 3 -interMesh hex ...`), padding 200. Padding 100 and 150 fail with
   "Could not construct a monotone low-curvature terminal transition".
3. Frozen-tail joint repair (`--voxel-size 1000 --frozen-head 40 --frozen-tail 40`, same rod
   options) -> `two_nephron_shell10_extended_repaired.swc`: lumen paths 1894.2 um (nephron 1)
   and 1799.7 um (nephron 2), min bend radius 55.97 / 57.63 um, min distance 77.1 um within
   a trace and 77.9 um between the traces.
4. Final run (from `mesh_generation/`):
   `ugshell -ex swc_to_neurite_projector_multiple_nephrons.lua -- -mergedSwc
   two_nephron_shell10_extended_repaired.swc -skipSmoothing 1 -centerlineScale 1 -radius 10
   -membraneThickness 10 -ogrid 12 -BoxRefs 3 -interMesh hex -prismInterThickness 10
   -interMinLayers 2 -interMaxLayers 2 -anisotropy 1.5 -padding 200 -numRefs 2`

The first attempt crashed in TetGen because pass 1 ran with the default BoxRefs 4. Its
terminals were aimed at the centres of a 16-cell OuterWall grid, so the BoxRefs 3 final run
(8 cells) moved every terminal 29-34 um sideways. That kinked the tails, the shell thinned to
2.6 um at 4 stations, and TetGen segfaulted. With matched options the sideways correction is
~5e-13 mm. Pass 1 and the final run must use identical `-BoxRefs` and padding.

## Validation

Generator validation PASS at r0, r1, r2. `check_refinement_quality.lua -refs 2 -mode 2`:
0 inverted/zero volumes, 0 hanging vertices.

| min corner scaled J | r0 | r1 | r2 |
|---|---|---|---|
| tet | 0.0303 | 0.0253 | 0.0253 |
| hex | 0.962 | 0.988 | 0.996 |
| prism | 0.498 | 0.470 | 0.471 |
| pyramid | 0.317 | 0.100 | 0.091 |

The worst tet is a far-field Inter tet (no projector parameters); 40 coarse tets are below 0.05.

Hex edge aspect ratio max (`mesh_generation/tools/hex_aspect_ratio.py`), r0 / r1:
Inter 4.41 / 5.82, Membrane 4.15 / 5.15, Lumen 8.02 / 9.86. None above 10. r2 was not measured
(1.8 GB flat file); in the single-trace best mesh the Lumen core reached 13.65 at r2.

Logs: `generation.log`, `quality_check.log`.
