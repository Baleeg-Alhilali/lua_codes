# UG4 build overlay — state of 2026-11-24

This folder reproduces the exact UG4 build used for the true-scale fourth
trace work (mesh generator, NeuriteProjector, TetGen wrapper, pressure-trace
interface diagnostics). `UG4_promesh_ogrid` itself is not a git repository;
`ugcore` and the plugins are clones of the public UG4 repositories with local
changes, and `plugins/neuro_collection` is not under git at all. Everything
needed is therefore stored here.

## Contents

| Path | What |
|---|---|
| `patches/ugcore.patch` | all local changes of `ugcore` against `46b9b57a8` (16 files) |
| `patches/plugin_NavierStokes.patch` | local changes of `plugins/NavierStokes` against `8df0ce2` (5 files) |
| `neuro_collection/` | complete source of `plugins/neuro_collection` (no build products) |
| `externals_EigenForUG4_untracked/` | 9 files present in `externals/EigenForUG4` but untracked upstream |
| `ug4_root/CMakeLists.txt`, `ug4_root/dot_ughub/` | ug4 root files from the ughub setup |
| `SHA256SUMS_installed.txt` | hashes of every overlay-provided file as installed in the UG4 tree |
| `apply_overlay.sh` | applies everything to a UG4 tree, verifies hashes, optionally builds |

## Upstream commits

| Repository | Commit | Local changes |
|---|---|---|
| ugcore (github.com/UG4/ugcore) | 46b9b57a8c8398939bf1b6a4661396c863f6a723 | patch |
| plugin_NavierStokes | 8df0ce228312397f10638219ba39383dbf59b4ac | patch |
| plugin_ConvectionDiffusion | c55e90170fc1482ddf54f2989d3418b7dbb545a6 | none |
| plugin_Limex | cb076d34a8f7fb68aa139486216468c2adf31533 | none |
| plugin_LuaShell | f4bfa0e6e3a61459330817399161ef2b94ac2238 | none (disabled in build) |
| plugin_ProMesh | 9f3ee2ea2a4b27cab9be59e814bc57e354b1a8e3 | none |
| plugin_SuperLU6 | 50b43fdac91aba42057afedafdfb0d32e6c099ce | none |
| external_BoostForUG4 | dbdd3c8cc7079c056f022d5f22545f18d5edf0f5 | none |
| external_EigenForUG4 | 0ebff70a3d12b664beefab1b5b9b73515330a288 | 9 untracked files (copied) |
| tool_tetgen (`tools/tetgen`) | 20c21fa6d08d3c036212ac070d0761afc51339e2 | none (needed: `tetgen.h`) |
| SuperLU6 submodule `external/superlu` (xiaoyeli/superlu) | 83a3c82b9e44c966ca2bc26991ffdb2bf63e1e2b (v7.0.1) | none (`git submodule update --init --recursive`) |
| neuro_collection | not git | full copy |

Key post-change hashes (also in `SHA256SUMS_installed.txt`):

- `ugcore/.../projectors/neurite_projector.h` `914862019aba9df74b101018df5de015f0f6caa7c426931dd2c738c6b72ee280`
- `ugcore/.../projectors/neurite_projector.cpp` `5370a773ff6264b4aa03f312848bbf54ec023ad65dac829cf34a699fc60fe941`
- `ugcore/.../grid_generation/tetrahedralization.cpp` `51b0b40b4436155fe3b1c063bba7ba612e9dd0c963d079afecce3585721e2d62`
- `neuro_collection/grid_generation/neurites_from_swc.cpp` `300129f941927a4ff1e031556468c8e15ecbb6af0e0f0979cdf61e8709a64ae4` (2026-11-24: linear outward caps, checker lineage/mode 4, multi-nephron hex shell; previous `c61a0c30…`)
- `ugcore/.../disc_util/fe_geom.cpp` `112efd8b2f24f29c55225304780e365017754384be8faf3e516ed97d7ae2e25d` (2026-11-28, bug fix 1 below)
- `ugcore/.../preconditioner/line_smoothers.h` `3d2e71f215bacf68bb378afdc2ab8833e8eee03d5ae3c4123363c407a7e0bc04` (2026-11-28, bug fix 2 below; previous `f653c99d…`)
- `neuro_collection/pressure_trace_constraint.cpp` `5e0d776fb4e939036ebebb21f2094f3e82ea99af9f686354a040526f04b8e63c`
- `neuro_collection/vertex_grid_function_data.h` `e9cfd106b98970d1e44a4940e5c842e67def33b3f24e03940fbd19c31369000b` (2026-11-27, new: exact vertex-position lookup of a nodal grid-function value, registered as `VertexGridFunctionNumberData` in `neuro_collection_plugin.cpp` `c0bb4be823033ef5a7bb6e011b6a00d714447c9d37b9d6f6bc8f93e38bd72725`; used for the solvent-drag water flux)

## Bug fixes: uninitialised members (2026-11-28)

Found on KAUST Ibex, where every parallel run and some large serial runs
segfaulted; the Mac build only survived because the garbage happened to be 0.

1. `ugbase/lib_disc/spatial_disc/disc_util/fe_geom.cpp`: no `DimFEGeometry`
   constructor initialised `m_nip` or `m_nsh`. The flow scripts use
   `darcyMembraneEq:value()` as the Apical traction with inner subset Lumen,
   so the Membrane FE export is evaluated on Lumen elements. On a rank without
   Membrane elements the geometry is never updated: `local_ips()` is NULL,
   Lumen elements without an Apical face also pass NULL, and
   `ConvectionDiffusionFE::ex_value` (convection_diffusion_fe.cpp:1041) loops
   to the garbage `num_ip()`. Fix: `m_nip(0)` and `m_nsh(0)` in all three
   constructors.
2. `ugbase/lib_disc/operator/preconditioner/line_smoothers.h`: `m_ind_end` was
   not initialised in the `LineGaussSeidel` and `LineVanka` constructors. Under
   `UzawaBase` the smoother gets the velocity slice, `update()` finds no level
   with that size and leaves `m_ind_end` unset, and the y-sweep (line 634) read
   out of bounds. Fix: `m_ind_end = 0`. **Consequence: the y/z line sweeps have
   never run in any of our Uzawa runs (Mac or Ibex); the smoother has been
   x-ordered Gauss–Seidel only.** The fix keeps that behaviour, so earlier
   results are unchanged.

Checks: Mac serial r1 flow and `mpirun -np 4` r0 / `-np 16` r1 reproduce the
pre-fix Mac numbers; Ibex 4- and 16-rank runs now match them (see
`docs/UG4_UNINITIALISED_MEMBER_FIXES_2026-11-28.md`).

## Limits

- `SparseMatrix` stores row starts/ends and columns as `std::vector<int>`, so
  one process holds at most ~2^31 matrix entries (including fragmentation
  slack). Serial r3 flow (19.66 M DoFs) and serial r2 transport (8.23 M DoFs,
  9 components) segfault in `SparseMatrix::get_index`
  (sparsematrix_impl.h:563) via `AddLocalMatrixToGlobal`. Run large cases in
  parallel; keep well below ~5 M DoFs per rank.
- "Number of DoFs (All Procs)" differs between serial (323542) and 16 ranks
  (323388) for the r1 fourth-trace flow on both machines; this is a counting
  quirk of the statistic, not a mesh difference (fluxes agree).

## Build configuration used (this workstation)

macOS 27.2.1, Apple clang 21.0.0, CMake 4.3.2, Open MPI 5.0.9.
CMake: Release, DIM=ALL, CPU=ALL, PRECISION=double, PARALLEL=ON, LAPACK=ON,
BLAS=ON (Accelerate), INTERNAL_BOOST=ON, LINK_TETGEN=ON, tetgen=ON,
COMPILE_INFO=ON, STATIC_BUILD=OFF, EMBEDDED_PLUGINS=OFF; plugins ON:
ConvectionDiffusion, Limex, NavierStokes, ProMesh, SuperLU6
(USE_INTERNAL_SUPERLU=ON), neuro_collection; LuaShell OFF.

## Runtime notes

- The nephron importer sets `UG_TETGEN_DOUBLE_PRECISION=1` unless the
  variable is already set (core default stays single precision).
- `UG_TETGEN_MIN_DIHEDRAL` (degrees) is an opt-in TetGen quality bound; not
  used for the reported meshes.
- NeuriteProjector serializes a radial-fade pair from class version 1; UGX
  files written with this build need this build (older files still load).
- `UG_NEPHRON_PROJECTED_CAPS=1` restores the fully projected outward caps
  (default since 2026-11-24: caps refine linearly, base quads stay on the tube
  map; see `docs/ROD_REPAIR_AND_LINEAR_CAPS_2026-11-24.md`).

## Linux / Ibex build

Tested on KAUST Ibex: system GCC 11.4.1, modules `cmake/3.28.4/gnu-11.3.1` and
`openmpi/4.1.4/gnu11.2.1`; `BLAS` and `LAPACK` both set to
`/usr/lib64/libopenblas.so` (OpenBLAS 0.3.21, contains LAPACK). UG4's CMake
resets `CMAKE_CXX_FLAGS`; pass extra flags as `-DCXX_FLAGS="-g" -DC_FLAGS="-g"`
(e.g. for debug symbols and `addr2line` backtraces). Serial runs reproduce
the Mac to roundoff (r1 flow: same DoFs and iterations, pressures differ in
the 13th digit).
