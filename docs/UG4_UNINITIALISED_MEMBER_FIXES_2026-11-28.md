# UG4 uninitialised-member fixes and flow solver options — 2026-11-28

Status: **two UG4 bug fixes (no change in results on the Mac) and new
command-line solver options with unchanged defaults.** Found while setting
up the KAUST Ibex build (ugcore 46b9b57a8 + `ug4_build_overlay`, commit
a9a5150), where every parallel run and some large serial runs segfaulted.

## Bug 1: `DimFEGeometry` leaves `m_nip` / `m_nsh` uninitialised

`ugcore/ugbase/lib_disc/spatial_disc/disc_util/fe_geom.cpp`: none of the three
constructors set `m_nip` or `m_nsh`. The flow scripts use
`darcyMembraneEq:value()` as the Apical normal traction with inner subset
Lumen, so the Membrane FE export is evaluated on every Lumen element. On a
rank without Membrane elements the Membrane geometry is never updated
(`local_ips()` NULL, `num_ip()` garbage); Lumen elements without an Apical
face also pass NULL integration points, so the check in
`ConvectionDiffusionFE::ex_value` (convection_diffusion_fe.cpp:1041) matches
and the loop runs to the garbage count. Serial runs survive because Membrane
is subset 0 and is assembled first. Fix: `m_nip(0)` and `m_nsh(0)` in all
three constructors.

## Bug 2: `LineGaussSeidel` / `LineVanka` leave `m_ind_end` uninitialised

`ugcore/ugbase/lib_disc/operator/preconditioner/line_smoothers.h`. Under
`UzawaBase` the smoother is applied to the velocity slice; `update()` finds
no grid level of that size, returns false, and `m_ind_end` keeps its garbage
value. On the Mac it was 0 (y/z sweeps skipped); on Ibex it was large and the
y-sweep (line 634) read out of bounds. Fix: `m_ind_end = 0` in both
constructors.

**Consequence:** the y/z line sweeps have never run in any Uzawa run, on the
Mac or Ibex. The "line Gauss–Seidel" smoother of all flow results so far is
x-ordered Gauss–Seidel. The fix keeps that behaviour.

## Limit: at most ~2^31 matrix entries per process

`SparseMatrix` stores row starts/ends and columns as `std::vector<int>`.
Serial r3 flow (19.66 M DoFs) and serial r2 transport (8.23 M DoFs,
9 components) segfault in `SparseMatrix::get_index` (sparsematrix_impl.h:563)
via `AddLocalMatrixToGlobal`. Run large cases in parallel and keep well below
~5 M DoFs per rank.

## Flow solver options

`code/flow/nephron_flow_fourth_pad100.lua` (terminal-dependent parameters):

| Option | Default | Allowed |
|---|---|---|
| `-preSmooth` | 2 | integer ≥ 0 |
| `-postSmooth` | 2 | integer ≥ 0 |
| `-cycle` | `V` | `V`, `W`, `F` |
| `-linSolver` | `bicgstab` | `bicgstab`, `gmres` |
| `-gmresRestart` | 50 | integer > 0 (gmres only) |

`code/coupled/nephron_flow_transport_standalone.lua` takes the same options
for its flow block only. Its defaults stay as before: `-linSolver` is
`bicgstab` for FE Darcy and `gmres` for FV1, and `-gmresRestart` is 100.
Both scripts print the chosen settings at startup.

## Tests (Mac, rebuilt UG4, best mesh `fourth_trace_best_mesh.ugx`, reduction 1e-10)

| Test | DoFs | Iterations (avg. reduction) | Apical Stokes / Darcy (mm^3/s) |
|---|---:|---|---|
| T1 serial r1, defaults | 323,542 | 42 (5.739063e-01) | 8.997234e-06 / -4.455976e-05 |
| T2 4 ranks r0, defaults | 43,298 | 2 | 8.365926e-07 / -4.085471e-05 |
| T3 16 ranks r1, defaults | 323,388 | 45 (5.895090e-01) | 8.997234e-06 / -4.455976e-05 |
| T4 serial r1, 4+4 smoothing | 323,542 | 28 (3.929537e-01) | 8.997235e-06 / -4.455976e-05 |
| T4 serial r1, W-cycle | 323,542 | 42 (5.739063e-01) | 8.997234e-06 / -4.455976e-05 |
| T4 serial r1, F-cycle | 323,542 | 42 (5.739063e-01) | 8.997234e-06 / -4.455976e-05 |
| T4 serial r1, GMRES(50) | — | **NaN at the first iteration** | — |
| T4 8 ranks r1, GMRES(50) | 323,388 | 2 restart cycles (100 inner) | 8.997235e-06 / -4.455976e-05 |

T1 matches the pre-fix Mac run exactly (flow inlet -4.857653e-04, outlet
4.536499e-04; mean pressure inlet 2.840451029987e+06, outlet
2.666642883300e+06). T2 and T3 match the Ibex numbers after the fixes. The
DoF count differs between serial and parallel runs because of how the
statistic counts DoFs; the fluxes agree.

- W and F give the V result exactly at r1. With two levels and an exact
  coarse solve, all three cycles do the same work. They differ only from r2
  on.
- GMRES gives NaN in serial whenever multigrid has two or more levels, for
  both the FE (line GS) and the FV1 (ILU) Uzawa smoother. The 2026-11-26 FV1
  script on the old pad100 mesh fails the same way. In parallel it converges
  (FV1 and FE, 8 ranks), and the serial r0 case (a single level) also
  converges. This was not seen before because all earlier GMRES runs used 8
  ranks. It is not caused by the new options; the cause is not found yet.
  Use `-linSolver gmres` with MPI only.
- The coupled standalone script at r0 (4 ranks, one 0.1 s step) gives an
  identical flow solve before and after the change. Its interstitial
  positivity check fails the same way in both versions.

Test outputs were written to the session scratchpad and deleted.
