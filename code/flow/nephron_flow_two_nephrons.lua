------------------------------------------------------------------------------------------
--  Steady Stokes--Darcy flow, two nephrons in one shared interstitium, FE Darcy
--
--  Author:   Baleeg Alhilali
--  Date:     2026-11-29
--  Based on: code/flow/nephron_flow_joint_pad100.lua (physics) and
--            code/flow/nephron_flow_fourth_pad100.lua (solver options)
--
--  Nephron 1 = third trace (subsets *_1), nephron 2 = fourth trace (subsets *_2),
--  shared Inter and OuterWall.
--  Lumen:        Stokes FV1
--  Membrane:     Darcy FE
--  Interstitium: Darcy FE
--  Interface:    pressure trace (one constraint per nephron), Darcy normal traction
--                and BJS slip on Apical
--
--  Run (8 ranks, Model root):
--  mpirun -np 8 <UG4>/bin/ugshell -ex code/flow/nephron_flow_two_nephrons.lua -numRefs 1
--  Results: docs/TWO_NEPHRON_FLOW_TRANSPORT_2026-11-29.md
------------------------------------------------------------------------------------------

------------------------------------------------------------------------------------------
-- Initiation
------------------------------------------------------------------------------------------

totalStartTime = GetClockS()

-- Model root from this script's location (Model/code/flow/<script>.lua)
scriptPath = debug.getinfo(1, "S").source
if scriptPath:sub(1, 1) == "@" then scriptPath = scriptPath:sub(2) end
if scriptPath:sub(1, 1) ~= "/" then
    scriptPath = CurrentWorkingDirectory() .. "/" .. scriptPath
end
MODEL_ROOT = scriptPath:match("^(.*)/code/flow/[^/]+$")
if MODEL_ROOT == nil then
    print("Expected this script inside Model/code/flow: " .. scriptPath)
    exit()
end

ug_load_script("ug_util.lua")
ug_load_script("util/load_balancing_util.lua")

dim = 3
InitUG(dim, AlgebraType("CPU", 1))

------------------------------------------------------------------------------------------
-- Parameters
------------------------------------------------------------------------------------------

-- Units: mm, s; velocity mm/s, kinematic pressure mm^2/s^2, permeability mm^2

-- Fluid parameters
kinematicViscosity = 1.0                         -- [mm^2/s]

-- Permeabilities
membranePermeability = 7.0e-12                   -- [mm^2]
interPermeability    = 1.0e-11                   -- [mm^2]
bjsPermeability      = 1.0e-13                   -- [mm^2]  Beavers-Joseph-Saffman

-- Interface parameters
bjsAlpha        = 0.2                            -- [-]
normalImpedance = 1.0e3                          -- [mm/s]

-- Boundary pressures
outerKinematicPressure  = 6.132812e5             -- [mm^2/s^2]  OuterWall, calibrated below
outletKinematicPressure = 2.6664474e6            -- [mm^2/s^2]  Outlets

-- Inflow
inletFlowRate = 5.0e-4                           -- [mm^3/s]  30 nL/min per nephron

-- Numerical parameters
pressureScale                         = 1.0e4    -- [-]  p_darcy_scaled = p / pressureScale
firstDistributionLevel                = 0        -- [-]
interfaceConservationTolerancePercent = 1.0e-1   -- [%]  output gate

-- Mesh-dependent parameters (two_nephron_shell10.ugx, mesh README; Inlet_i vertex centroids)
inletCenters = {
    {0.062917, 0.474440, 0.180885},              -- [mm]  nephron 1, x-min wall
    {0.544626, 0.474440, 0.533912}               -- [mm]  nephron 2, z-max wall
}
inletDirections = {
    {1.0, 0.0, 0.0},                             -- [-]   into the lumen
    {0.0, 0.0, -1.0}                             -- [-]   inlet 2 on z-max
}
inletRadius = 1.0e-2                             -- [mm]

-- Poiseuille inlet: u_mean = Q / (pi R^2), u_max = 2 u_mean
meanInletVelocity    = inletFlowRate / (math.pi * inletRadius * inletRadius)  -- [mm/s]
maximumInletVelocity = 2.0 * meanInletVelocity                                -- [mm/s]

------------------------------------------------------------------------------------------
-- Terminal-dependent parameters
------------------------------------------------------------------------------------------

gridName = util.GetParam("-grid",
    MODEL_ROOT .. "/mesh_generation/meshes/2026-11-29_two_nephron_shell10/two_nephron_shell10.ugx",
    "grid file")
numRefs = util.GetParamNumber("-numRefs", 1, "number of refinements")

gridBaseName = gridName:match("([^/\\]+)%.%w+$")
outputName = util.GetParam("-output",
    MODEL_ROOT .. "/Results/" .. os.date("%Y-%m-%d") .. "_flow_" .. gridBaseName
        .. "/flow_" .. gridBaseName .. "_" .. os.date("%d%b_%Hh"),
    "VTK output prefix (kept results: Results/<date>_<desc>/)")
outputDirectory = outputName:match("^(.*)/[^/]*$")
if outputDirectory ~= nil then os.execute("mkdir -p \"" .. outputDirectory .. "\"") end

-- Solver options
preSmooth    = util.GetParamNumber("-preSmooth", 2, "GMG pre-smoothing steps")
postSmooth   = util.GetParamNumber("-postSmooth", 2, "GMG post-smoothing steps")
cycleType    = util.GetParam("-cycle", "V", "GMG cycle: V, W or F")
linSolver    = util.GetParam("-linSolver", "bicgstab", "outer Krylov solver: bicgstab or gmres")
gmresRestart = util.GetParamNumber("-gmresRestart", 50, "GMRES restart length (gmres only)")
baseSolverChoice = util.GetParam("-baseSolver", "iterative",
    "GMG coarse solver: iterative or superlu (superlu: temporary option)")

if cycleType ~= "V" and cycleType ~= "W" and cycleType ~= "F" then
    print("Unknown -cycle " .. cycleType .. " (use V, W or F)")
    exit()
end
if baseSolverChoice ~= "iterative" and baseSolverChoice ~= "superlu" then
    print("Unknown -baseSolver " .. baseSolverChoice .. " (use iterative or superlu)")
    exit()
end
if linSolver ~= "bicgstab" and linSolver ~= "gmres" then
    print("Unknown -linSolver " .. linSolver .. " (use bicgstab or gmres)")
    exit()
end

------------------------------------------------------------------------------------------
-- Functions
------------------------------------------------------------------------------------------

-- Parabolic (Poiseuille) velocity for centre c and direction d, zero on and outside the rim
function ParabolicInlet(x, y, z, c, d)
    local dx, dy, dz = x - c[1], y - c[2], z - c[3]
    local axial = dx * d[1] + dy * d[2] + dz * d[3]
    local rx, ry, rz = dx - axial * d[1], dy - axial * d[2], dz - axial * d[3]
    local radiusSquared = rx * rx + ry * ry + rz * rz
    local profile = math.max(0.0, 1.0 - radiusSquared / (inletRadius * inletRadius))
    if radiusSquared >= inletRadius * inletRadius * (1.0 - 1.0e-6) then
        profile = 0.0
    end
    return maximumInletVelocity * profile * d[1],
        maximumInletVelocity * profile * d[2],
        maximumInletVelocity * profile * d[3]
end

function InletVelocity1(x, y, z, t)
    return ParabolicInlet(x, y, z, inletCenters[1], inletDirections[1])
end

function InletVelocity2(x, y, z, t)
    return ParabolicInlet(x, y, z, inletCenters[2], inletDirections[2])
end

-- Iterative GMG coarse-level solver (no direct solver), solved tightly so the outer
-- Krylov method sees an essentially fixed preconditioner.  ILUT(1e-4), not ILU: the
-- Galerkin coarse operator gets harder with each refinement, and ILU needed up to 907
-- BiCGStab steps per call at two-nephron r1 and exceeded the 2000-step cap at r2
-- (docs/TWO_NEPHRON_FLOW_TRANSPORT_2026-11-29.md)
function IterativeCoarseSolver()
    return {
        type = "bicgstab",
        precond = ILUT(1.0e-4),     -- [ILUT(threshold), {type = "ilu"}]
        convCheck = {type = "standard", iterations = 2000, absolute = 1.0e-14,
                     reduction = 1.0e-10, verbose = false}
    }
end

-- True defect b - A x per component
function PrintComponentDefects(tag)
    local defect = rhsOriginal:clone()
    VecAssign(defect, rhsOriginal)
    matrix:apply_sub(defect, solution)
    local names = {"u", "v", "w", "p_stokes", "p_darcy_scaled"}
    local line = "True component defects (" .. tag .. "):"
    for i = 1, 5 do
        local factors = {0, 0, 0, 0, 0}
        factors[i] = 1
        local componentDefect = defect:clone()
        ScaleGF(componentDefect, defect, factors)
        line = line .. string.format(" %s=%.6e", names[i], VecNorm(componentDefect))
    end
    print(line .. string.format(" all=%.6e", VecNorm(defect)))
end

-- Element-wise x, y, z components of a vector field (for VTK output)
function VectorComponents(vectorData)
    local components = {}
    for component = 0, 2 do
        components[component + 1] = UserVectorEntryAdapter3d()
        components[component + 1]:set_vector(vectorData, component)
    end
    return components
end

function WriteDarcyOutput(suffix, subset, velocity)
    local components = VectorComponents(velocity)
    local output = VTKOutput()
    output:clear_selection()
    output:select_nodal("p_darcy_scaled", "pressure_kinematic")
    output:select_element(velocity, "velocity_mm_s")
    output:select_element(components[1], "u")
    output:select_element(components[2], "v")
    output:select_element(components[3], "w")
    output:print_subsets(outputName .. suffix, physicalSolution, subset, 0, 0.0)
end

------------------------------------------------------------------------------------------
-- Discretization
------------------------------------------------------------------------------------------

print("Steady two-nephron Stokes--Darcy flow (FE Darcy)")
print("Grid: " .. gridName)
print("Refinements: " .. numRefs)
print("MPI processes: " .. NumProcs())
print(string.format(
    "Inlet: Q=%.6e mm^3/s (%.6g nL/min) per nephron, R=%.6e mm, u_mean=%.6e mm/s",
    inletFlowRate, inletFlowRate * 6.0e4, inletRadius, meanInletVelocity))
for i = 1, 2 do
    print(string.format("Inlet %d: centre (%.6f, %.6f, %.6f) mm, direction (%g, %g, %g)", i,
        inletCenters[i][1], inletCenters[i][2], inletCenters[i][3],
        inletDirections[i][1], inletDirections[i][2], inletDirections[i][3]))
end
print(string.format("OuterWall %.6e mm^2/s^2 (%.1f Pa), Outlets %.6e mm^2/s^2 (%.1f Pa)",
    outerKinematicPressure, outerKinematicPressure * 1.0e-3,
    outletKinematicPressure, outletKinematicPressure * 1.0e-3))
print(string.format("Solver: %s + GMG %s-cycle, %d pre / %d post smoothing steps, %s coarse solve",
    linSolver == "gmres" and string.format("GMRES(%d)", gmresRestart) or "BiCGStab",
    cycleType, preSmooth, postSmooth, baseSolverChoice))

--------------------------------------------------------------------------------
-- Domain and approximation space
--------------------------------------------------------------------------------

dom = Domain()
dom:create_additional_subset_handler("projSH")
LoadDomain(dom, gridName)

balancer.firstDistLvl = firstDistributionLevel
balancer.parametersParsed = true
balancer.RefineAndRebalanceDomain(dom, numRefs)

print(dom:domain_info():to_string())

allSubsets = "Lumen_1,Lumen_2,Membrane_1,Membrane_2,Inter," ..
    "Apical_1,Apical_2,Basolateral_1,Basolateral_2,OuterWall," ..
    "MembraneWall_1,MembraneWall_2,Inlet_1,Inlet_2,Outlet_1,Outlet_2," ..
    "TripleJunction_1,TripleJunction_2"
velocitySubsets = {"Lumen_1", "Lumen_2", "Apical_1", "Apical_2", "Inlet_1", "Inlet_2",
    "Outlet_1", "Outlet_2", "TripleJunction_1", "TripleJunction_2"}
stokesPressureSubsets = {"Lumen_1", "Lumen_2", "Membrane_1", "Membrane_2",
    "Apical_1", "Apical_2", "Basolateral_1", "Basolateral_2",
    "MembraneWall_1", "MembraneWall_2", "Inlet_1", "Inlet_2",
    "Outlet_1", "Outlet_2", "TripleJunction_1", "TripleJunction_2"}

approxSpace = ApproximationSpace(dom)
approxSpace:add_fct({"u", "v", "w"}, "Lagrange", 1, velocitySubsets)
approxSpace:add_fct({"p_stokes"}, "Lagrange", 1, stokesPressureSubsets)
approxSpace:add_fct("p_darcy_scaled", "Lagrange", 1, allSubsets)
approxSpace:init_levels()
approxSpace:init_top_surface()
approxSpace:print_statistic("component")

--------------------------------------------------------------------------------
-- Stokes equation (Lumen_1, Lumen_2)
--------------------------------------------------------------------------------

stokesEq = NavierStokesFV1({"u", "v", "w", "p_stokes"}, {"Lumen_1", "Lumen_2"})
stokesEq:set_stokes(true)
stokesEq:set_laplace(false)
stokesEq:set_kinematic_viscosity(kinematicViscosity)
stokesEq:set_exact_jacobian(true)
stokesEq:set_upwind("lps")
stokesEq:set_peclet_blend(false)
stokesEq:set_stabilization("fields", "cor")
stokesEq:set_pac_upwind(false)

-- Inlets: parabolic velocity profiles
stokesInlet = NavierStokesInflow(stokesEq)
stokesInlet:add("InletVelocity1", "Inlet_1")
stokesInlet:add("InletVelocity2", "Inlet_2")

-- Outlets: no normal viscous stress; the outlet pressure enters as traction below
stokesOpenBoundary = NavierStokesNoNormalStressOutflow(stokesEq)
stokesOpenBoundary:add("Outlet_1,Outlet_2")

-- Lumen rims: no slip
stokesRim = NavierStokesWall(stokesEq)
stokesRim:add("TripleJunction_1,TripleJunction_2")

-- Apical: BJS tangential friction and normal impedance
stokesBJS = NavierStokesWSBCFV1(stokesEq)
stokesBJS:add("Apical_1,Apical_2")
stokesBJS:set_sliding_factor(bjsAlpha * kinematicViscosity / math.sqrt(bjsPermeability))
stokesBJS:set_sliding_limit(0.0)
stokesBJS:set_normal_factor(normalImpedance)

-- Stokes pressure is inactive outside the lumens
inactiveStokes = DirichletBoundary()
inactiveStokes:add(0.0, "p_stokes",
    "Membrane_1,Membrane_2,Basolateral_1,Basolateral_2,MembraneWall_1,MembraneWall_2")

--------------------------------------------------------------------------------
-- Darcy equation (Membrane_1, Membrane_2 and shared Inter)
--------------------------------------------------------------------------------

darcyMembraneEq = ConvectionDiffusionFE("p_darcy_scaled", "Membrane_1,Membrane_2")
darcyMembraneEq:set_mass_scale(0.0)
darcyMembraneEq:set_diffusion(membranePermeability / kinematicViscosity * pressureScale)

darcyInterEq = ConvectionDiffusionFE("p_darcy_scaled", "Inter")
darcyInterEq:set_mass_scale(0.0)
darcyInterEq:set_diffusion(interPermeability / kinematicViscosity * pressureScale)

-- OuterWall: fixed interstitial pressure
darcyOuterPressure = DirichletBoundary()
darcyOuterPressure:add(outerKinematicPressure / pressureScale, "p_darcy_scaled", "OuterWall")

-- Darcy pressure is inactive inside the lumens
inactiveDarcy = DirichletBoundary()
inactiveDarcy:add(0.0, "p_darcy_scaled", "Lumen_1,Lumen_2,Inlet_1,Inlet_2,Outlet_1,Outlet_2")

--------------------------------------------------------------------------------
-- Interface coupling (Apical_1, Apical_2)
--------------------------------------------------------------------------------

-- Pressure continuity p_stokes = pressureScale * p_darcy_scaled; merges the Stokes
-- and Darcy flux rows so the normal flux is conserved.  One constraint per nephron,
-- so each reports its own assembled transmembrane water flux.
pressureTraces = {}
for i = 1, 2 do
    pressureTraces[i] = PressureTraceConstraint("p_stokes", "p_darcy_scaled",
        "Apical_" .. i .. ",TripleJunction_" .. i)
    pressureTraces[i]:set_pressure_scale(pressureScale)
end

--------------------------------------------------------------------------------
-- Global discretization
--------------------------------------------------------------------------------

domainDisc = DomainDiscretization(approxSpace)
domainDisc:add(stokesEq)
domainDisc:add(stokesInlet)
domainDisc:add(stokesOpenBoundary)
domainDisc:add(stokesRim)
domainDisc:add(stokesBJS)
domainDisc:add(darcyMembraneEq)
domainDisc:add(darcyInterEq)
domainDisc:add(pressureTraces[1])
domainDisc:add(pressureTraces[2])
domainDisc:add(darcyOuterPressure)
domainDisc:add(inactiveDarcy)
domainDisc:add(inactiveStokes)
domainDisc:add(OneSideP1Constraints())

-- Normal traction: Darcy pressure on Apical, outlet pressure on Outlet
darcyPressure = pressureScale * darcyMembraneEq:value()
for _, component in ipairs({
    {"u", util.CreateConstUserVector3d(1.0, 0.0, 0.0)},
    {"v", util.CreateConstUserVector3d(0.0, 1.0, 0.0)},
    {"w", util.CreateConstUserVector3d(0.0, 0.0, 1.0)}
}) do
    local interfaceTraction = NeumannBoundary(component[1], "fv1")
    interfaceTraction:add(darcyPressure * component[2], "Apical_1,Apical_2", "Lumen_1,Lumen_2")
    domainDisc:add(interfaceTraction)

    local outletTraction = NeumannBoundary(component[1], "fv1")
    outletTraction:add(outletKinematicPressure * component[2], "Outlet_1,Outlet_2",
        "Lumen_1,Lumen_2")
    domainDisc:add(outletTraction)
end

------------------------------------------------------------------------------------------
-- Solver
------------------------------------------------------------------------------------------

-- Uzawa smoother: line Gauss-Seidel on velocity, ILU on the Stokes pressure Schur
-- complement approximated by the pressure mass matrix / viscosity
lineGS = LineGaussSeidel(approxSpace)
lineGS:set_num_steps(1, 1, 1, 1, 1, 1)

pressureILU = ILU()
pressureILU:set_damp(1.0)
pressureILU:set_inversion_eps(1.0e-30)

schurMassEq = ConvectionDiffusionFV1("p_stokes", "Lumen_1,Lumen_2")
schurMassEq:set_mass_scale(1.0)
schurMassEq:set_diffusion(0.0)
schurMassDisc = DomainDiscretization(approxSpace)
schurMassDisc:add(schurMassEq)
schurMassDisc:add(OneSideP1Constraints())
schurMassOp = AssembledLinearOperator(schurMassDisc)

uzawa = UzawaBase({"p_stokes"})
uzawa:set_forward_iter(lineGS)
uzawa:set_schur_iter(pressureILU)
uzawa:set_backward_iter(lineGS)
uzawa:set_schur_operator_update(schurMassOp, 1.0 / kinematicViscosity)

solverDesc = {
    type = linSolver,                   -- -linSolver: ["bicgstab", "gmres"]; gmres built below
    precond = {
        type       = "gmg",             -- ["gmg", "ilu", "ilut", "jac", "gs", "sgs"]
        approxSpace    = approxSpace,
        discretization = domainDisc,
        rap        = true,              -- Galerkin coarse operators
        smoother   = uzawa,             -- ["ilu", "ilut", "jac", "gs", "sgs"] or a Lua smoother object
        cycle      = cycleType,         -- -cycle: ["V", "F", "W"]
        preSmooth  = preSmooth,         -- -preSmooth
        postSmooth = postSmooth,        -- -postSmooth
        baseSolver = baseSolverChoice == "superlu" and "superlu" or IterativeCoarseSolver(),  -- -baseSolver
        baseLevel  = 0,
        gatheredBaseSolverIfAmbiguous = true,
        transfer = {
            type = "std",
            restrictionDamp  = 1.0,
            prolongationDamp = 1.0,
            enableP1LagrangeOptimization = true
        }
    },
    convCheck = {
        type       = "standard",
        iterations = 400,               -- maximum number of iterations
        absolute   = 1.0e-12,           -- absolute defect to be reached
        reduction  = 1.0e-10,           -- defect reduction to be reached
        verbose    = true
    }
}

util.solver.defaults.approxSpace = approxSpace
if linSolver == "gmres" then
    -- util.solver hard-codes GMRES(5); build GMRES(gmresRestart) directly
    solver = GMRES(gmresRestart)
    solver:set_preconditioner(util.solver.CreatePreconditioner(solverDesc.precond))
    solver:set_convergence_check(util.solver.CreateConvCheck(solverDesc.convCheck))
else
    solver = util.solver.CreateLinearSolver(solverDesc)
end

------------------------------------------------------------------------------------------
-- Initial conditions
------------------------------------------------------------------------------------------

solution = GridFunction(approxSpace)
solution:set(0.0)
domainDisc:adjust_solution(solution)
solution:set_consistent_storage_type()

------------------------------------------------------------------------------------------
-- Solve (steady)
------------------------------------------------------------------------------------------

matrix = AssembledLinearOperator(domainDisc)
rightHandSide = solution:clone()
domainDisc:assemble_linear(matrix, rightHandSide)
rhsOriginal = rightHandSide:clone()
PrintComponentDefects("initial")

print("Solving...")
solveStartTime = GetClockS()
solver:init(matrix, solution)
if not solver:apply(solution, rightHandSide) then
    print("Solver failed")
    exit()
end
solveTime = GetClockS() - solveStartTime
solution:set_consistent_storage_type()
PrintComponentDefects("final")

------------------------------------------------------------------------------------------
-- Output
------------------------------------------------------------------------------------------

-- Assembled interface rows of each nephron, captured before the pressure trace merges
-- them: the exact algebraic normal-flux conservation check
interfaceDefect = solution:clone()
for i = 1, 2 do pressureTraces[i]:capture_next_interface_defect() end
domainDisc:assemble_defect(interfaceDefect, solution)

physicalSolution = solution:clone()
ScaleGF(physicalSolution, solution, {1.0, 1.0, 1.0, 1.0, pressureScale})
physicalSolution:set_consistent_storage_type()

stokesVelocity = stokesEq:velocity()

darcyMembraneVelocity = DarcyVelocityLinker()
darcyMembraneVelocity:set_permeability(membranePermeability)
darcyMembraneVelocity:set_viscosity(kinematicViscosity)
darcyMembraneVelocity:set_density(1.0)
darcyMembraneVelocity:set_gravity(ConstUserVector(0.0))
darcyMembraneVelocity:set_pressure_gradient(darcyMembraneEq:gradient())

darcyInterVelocity = DarcyVelocityLinker()
darcyInterVelocity:set_permeability(interPermeability)
darcyInterVelocity:set_viscosity(kinematicViscosity)
darcyInterVelocity:set_density(1.0)
darcyInterVelocity:set_gravity(ConstUserVector(0.0))
darcyInterVelocity:set_pressure_gradient(darcyInterEq:gradient())

-- Per nephron: inlet/outlet flux, assembled reabsorption (Darcy rows), mean pressures
worstMismatchPercent = 0.0
totalOutlet, totalReabsorbed = 0.0, 0.0
for i = 1, 2 do
    local lumen = "Lumen_" .. i
    local sums = pressureTraces[i]:interface_defect_sums()
    local stokesRow, darcyRow, mismatch = sums[1], sums[2], sums[3]
    local mismatchPercent = 100.0 * math.abs(mismatch) /
        math.max(math.abs(stokesRow), math.abs(darcyRow), 1.0e-30)
    worstMismatchPercent = math.max(worstMismatchPercent, mismatchPercent)
    local inlet = IntegralNormalComponentOnManifold(stokesVelocity, physicalSolution, "Inlet_" .. i, lumen)
    local outlet = IntegralNormalComponentOnManifold(stokesVelocity, physicalSolution, "Outlet_" .. i, lumen)
    local pin = Integral(physicalSolution, "p_stokes", "Inlet_" .. i)
        / Integral(1.0, physicalSolution, "Inlet_" .. i)
    local pout = Integral(physicalSolution, "p_stokes", "Outlet_" .. i)
        / Integral(1.0, physicalSolution, "Outlet_" .. i)
    local pmean = Integral(physicalSolution, "p_stokes", lumen)
        / Integral(1.0, physicalSolution, lumen)
    totalOutlet = totalOutlet + outlet
    totalReabsorbed = totalReabsorbed + darcyRow
    print(string.format(
        "Nephron %d: inlet=%.6e outlet=%.6e reabsorbed=%.6e mm^3/s; outlet/Q=%.4f%% " ..
        "reabsorbed/Q=%.4f%% closure=%.4f%%; interface rows Stokes=%.6e Darcy=%.6e " ..
        "(mismatch %.3g%%)",
        i, inlet, outlet, darcyRow, 100.0 * outlet / inletFlowRate,
        100.0 * darcyRow / inletFlowRate,
        100.0 * (inletFlowRate - outlet - darcyRow) / inletFlowRate,
        stokesRow, darcyRow, mismatchPercent))
    print(string.format(
        "Nephron %d pressure [mm^2/s^2]: inlet=%.9e outlet=%.9e drop=%.6e lumen mean=%.9e",
        i, pin, pout, pin - pout, pmean))
end

outerWallWater = IntegralNormalComponentOnManifold(darcyInterVelocity, physicalSolution,
    "OuterWall", "Inter")
print(string.format("Total: outlets=%.6e reabsorbed=%.6e mm^3/s (%.4f%% of 2Q); " ..
    "closure 2Q-outlets-reabsorbed=%.4f%%; OuterWall water (reconstructed)=%.6e mm^3/s",
    totalOutlet, totalReabsorbed, 100.0 * totalReabsorbed / (2.0 * inletFlowRate),
    100.0 * (2.0 * inletFlowRate - totalOutlet - totalReabsorbed) / (2.0 * inletFlowRate),
    outerWallWater))

if worstMismatchPercent > interfaceConservationTolerancePercent then
    print(string.format("Interface conservation failed: %.6g%% > %.6g%%",
        worstMismatchPercent, interfaceConservationTolerancePercent))
    exit()
end

lumenOutput = VTKOutput()
lumenOutput:clear_selection()
lumenOutput:select_nodal({"u", "v", "w"}, "velocity_mm_s")
lumenOutput:select_nodal("p_stokes", "pressure_kinematic")
lumenOutput:print_subsets(outputName .. "_lumen", physicalSolution, "Lumen_1,Lumen_2", 0, 0.0)

WriteDarcyOutput("_membrane", "Membrane_1,Membrane_2", darcyMembraneVelocity)
WriteDarcyOutput("_inter", "Inter", darcyInterVelocity)

print("Output prefix: " .. outputName)
print(string.format("Solver time: %.3f s", solveTime))
print(string.format("Total time:  %.3f s", GetClockS() - totalStartTime))
print("Done")

------------------------------------------------------------------------------------------
-- End of File
------------------------------------------------------------------------------------------
