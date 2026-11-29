------------------------------------------------------------------------------------------
--  Quasi-steady Stokes--Darcy flow and multispecies transport, two nephrons in one
--  shared interstitium
--
--  Author:   Baleeg Alhilali
--  Date:     2026-11-29
--  Based on: code/coupled/nephron_flow_transport_standalone.lua (one nephron, physics,
--            transport and block solver) and code/flow/nephron_flow_two_nephrons.lua
--            (two-nephron flow)
--
--  Nephron 1 = third trace (subsets *_1), nephron 2 = fourth trace (subsets *_2).
--  Flow (steady, solved first and held):
--    Lumen_i: Stokes FV1;  Membrane_i, Inter: Darcy FE
--    Apical_i: pressure trace (one constraint per nephron), Darcy traction, BJS slip
--  Transport (backward Euler), Na+, K+, Cl-, urea, one field per compartment:
--    lumen    (Lumen_1 and Lumen_2, disjoint)
--    membrane (Membrane_1 and Membrane_2, disjoint)
--    inter    (shared Inter: ONE concentration per solute for both nephrons)
--    Apical/Basolateral leaks, basolateral Na/K pump, solvent drag
--  Block solve per step: (1) flow block with its own GMG, concentrations held;
--  (2) transport block with its own GMG, flow held.
--
--  Software/transport test stage, not a physiological model.
--
--  Run (Model root):
--  mpirun -np 32 <UG4>/bin/ugshell -ex code/coupled/nephron_transport_two_nephrons.lua \
--      -numRefs 1 -endTime 30 -dt 0.1 -outputEverySteps 10
--  Results: docs/TWO_NEPHRON_FLOW_TRANSPORT_2026-11-29.md
------------------------------------------------------------------------------------------

------------------------------------------------------------------------------------------
-- Initiation
------------------------------------------------------------------------------------------

totalStartTime = GetClockS()

-- Model root from this script's location (Model/code/coupled/<script>.lua)
scriptPath = debug.getinfo(1, "S").source
if scriptPath:sub(1, 1) == "@" then scriptPath = scriptPath:sub(2) end
if scriptPath:sub(1, 1) ~= "/" then
    scriptPath = CurrentWorkingDirectory() .. "/" .. scriptPath
end
MODEL_ROOT = scriptPath:match("^(.*)/code/coupled/[^/]+$")
if MODEL_ROOT == nil then
    print("Expected this script inside Model/code/coupled: " .. scriptPath)
    exit()
end

ug_load_script("ug_util.lua")
ug_load_script("util/load_balancing_util.lua")

dim = 3
InitUG(dim, AlgebraType("CPU", 1))

------------------------------------------------------------------------------------------
-- Parameters
------------------------------------------------------------------------------------------

-- Units: mm, s; velocity mm/s, kinematic pressure mm^2/s^2, permeability mm^2,
-- concentration mM, membrane permeability mm/s

-- General / physical constants
faradayConstant = 96485.0                        -- [C/mol]
gasConstant     = 8.31451                        -- [J/(mol K)]
temperature     = 310.15                         -- [K]

-- Fluid parameters
kinematicViscosity = 1.0                         -- [mm^2/s]

-- Darcy permeabilities
membranePermeability = 7.0e-12                   -- [mm^2]
interPermeability    = 1.0e-11                   -- [mm^2]
bjsPermeability      = 1.0e-13                   -- [mm^2]  Beavers-Joseph-Saffman

-- Interface parameters
bjsAlpha        = 0.2                            -- [-]
normalImpedance = 1.0e3                          -- [mm/s]

-- Boundary pressures (OuterWall from the two-nephron flow calibration)
outerKinematicPressure  = 6.132812e5             -- [mm^2/s^2]  OuterWall
outletKinematicPressure = 2.6664474e6            -- [mm^2/s^2]  Outlets

-- Inflow
inletFlowRate = 5.0e-4                           -- [mm^3/s]  30 nL/min per nephron

-- Solutes
soluteOrder = {"na", "k", "cl", "urea"}
soluteLabel = {na = "Na", k = "K", cl = "Cl", urea = "Urea"}
valency     = {na = 1, k = 1, cl = -1, urea = 0}                     -- [-]

-- Diffusion coefficients (free solution, all compartments)
diffusion = {na = 1.33e-3, k = 1.96e-3, cl = 2.03e-3, urea = 1.67e-3}  -- [mm^2/s]

-- Concentrations
inletConcentration = {na = 140.0, k = 4.9,  cl = 113.2, urea = 5.0}    -- [mM]
cellInitial        = {na = 19.6,  k = 2.0,  cl = 50.0,  urea = 1.0}    -- [mM]
interInitial       = {na = 0.0,   k = 4.66, cl = 0.0,   urea = 0.0}    -- [mM]
outerWallBath      = {na = 0.0,   k = 4.66, cl = 0.0,   urea = 0.0}    -- [mM]

-- Leak permeabilities (0 = no leak)
apicalPermeability      = {na = 1.00e-3, k = 0.0,     cl = 8.00e-4, urea = 3.78e-4}  -- [mm/s]
basolateralPermeability = {na = 0.0,     k = 7.40e-4, cl = 8.00e-4, urea = 3.70e-4}  -- [mm/s]
ghkLeak                 = {na = false,   k = false,   cl = false,   urea = false}    -- GHK or linear

-- Reflection coefficients (solvent drag (1 - sigma) J_v c_up; 1 = no drag)
reflectionApical      = {na = 0.0, k = 0.0, cl = 0.0, urea = 0.0}    -- [-]
reflectionBasolateral = {na = 0.0, k = 0.0, cl = 0.0, urea = 0.0}    -- [-]

-- Basolateral Na/K pump, 3 Na out : 2 K in
pumpEnabled      = true
pumpMaxCycleFlux = 0.036                         -- [mM mm/s]
pumpKNa          = 3.516                         -- [mM]
pumpKK           = 0.8584                        -- [mM]

-- Electrical potentials (fixed, GHK leaks only)
compartmentPotential = {lumen = 0.0, membrane = -0.050, inter = 0.0}  -- [V]

-- Numerical parameters
pressureScale                         = 1.0e4    -- [-]  p_darcy_scaled = p / pressureScale
firstDistributionLevel                = 0        -- [-]
interfaceConservationTolerancePercent = 1.0e-1   -- [%]
massBalanceTolerancePercent           = 1.0e-6   -- [%]  per-step discrete balance gate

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
dt      = util.GetParamNumber("-dt", 0.1, "time step [s]")
endTime = util.GetParamNumber("-endTime", 30.0, "end time [s]")
outputEverySteps = util.GetParamNumber("-outputEverySteps", 10, "VTK output every n steps")

gridBaseName = gridName:match("([^/\\]+)%.%w+$")
outputName = util.GetParam("-output",
    MODEL_ROOT .. "/Results/" .. os.date("%Y-%m-%d") .. "_transport_" .. gridBaseName
        .. "/transport_" .. gridBaseName .. "_" .. os.date("%d%b_%Hh"),
    "VTK output prefix (kept results: Results/<date>_<desc>/)")

-- Flow solver options
preSmooth    = util.GetParamNumber("-preSmooth", 2, "flow GMG pre-smoothing steps")
postSmooth   = util.GetParamNumber("-postSmooth", 2, "flow GMG post-smoothing steps")
cycleType    = util.GetParam("-cycle", "V", "flow GMG cycle: V, W or F")
linSolver    = util.GetParam("-linSolver", "bicgstab", "flow Krylov solver: bicgstab or gmres")
gmresRestart = util.GetParamNumber("-gmresRestart", 50, "flow GMRES restart length (gmres only)")
baseSolverChoice = util.GetParam("-baseSolver", "iterative",
    "flow GMG coarse solver: iterative or superlu (superlu: temporary option)")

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
if dt <= 0.0 or dt > endTime then
    print("-dt must be in (0, endTime]")
    exit()
end
if outputEverySteps < 1 or outputEverySteps ~= math.floor(outputEverySteps) then
    print("-outputEverySteps must be a positive integer")
    exit()
end

outputDirectory = outputName:match("^(.*)/[^/]*$")
if ProcRank() == 0 and outputDirectory ~= nil then
    os.execute("mkdir -p \"" .. outputDirectory .. "\"")
end
SynchronizeProcesses()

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

-- Comma list of "<name>_1,<name>_2" for several subset names
function BothNephrons(names)
    local list = {}
    for _, name in ipairs(names) do
        list[#list + 1] = name .. "_1"
        list[#list + 1] = name .. "_2"
    end
    return table.concat(list, ",")
end

-- Comma list of "<name>_i" for one nephron
function OneNephron(names, i)
    local list = {}
    for _, name in ipairs(names) do list[#list + 1] = name .. "_" .. i end
    return table.concat(list, ",")
end

-- Darcy velocity from the scaled pressure gradient of an equation (transport export)
function MakeDarcyTransportVelocity(eq, permeability)
    local velocity = DarcyVelocityLinker()
    velocity:set_permeability(permeability * pressureScale)
    velocity:set_viscosity(kinematicViscosity)
    velocity:set_density(1.0)
    velocity:set_gravity(ConstUserVector(0.0))
    velocity:set_pressure_gradient(eq:gradient())
    velocity:set_derivative_mask(1)
    return velocity
end

-- Element discs that export the convective velocities
function AddFlowExporters(disc)
    disc:add(stokesEq)
    disc:add(darcyMembraneEq)
    disc:add(darcyInterEq)
end

-- The complete Stokes--Darcy system with all its boundary conditions
function AddFlowSystem(disc)
    AddFlowExporters(disc)
    disc:add(stokesInlet)
    disc:add(stokesOpenBoundary)
    disc:add(stokesRim)
    disc:add(stokesBJS)
    disc:add(pressureTraces[1])
    disc:add(pressureTraces[2])
    disc:add(darcyOuterPressure)
    disc:add(inactiveDarcy)
    disc:add(inactiveStokes)
    for _, component in ipairs({
        {"u", util.CreateConstUserVector3d(1.0, 0.0, 0.0)},
        {"v", util.CreateConstUserVector3d(0.0, 1.0, 0.0)},
        {"w", util.CreateConstUserVector3d(0.0, 0.0, 1.0)}
    }) do
        local traction = NeumannBoundary(component[1], "fv1")
        traction:add(darcyPressure * component[2], apicalSubsets, lumenSubsets)
        disc:add(traction)
        local outlet = NeumannBoundary(component[1], "fv1")
        outlet:add(outletKinematicPressure * component[2], outletSubsets, lumenSubsets)
        disc:add(outlet)
    end
end

-- Hold fields at their current values (Dirichlet without a value)
function HoldFields(boundary, fields, subsets)
    for _, field in ipairs(fields) do boundary:add(field, subsets) end
end

-- Zero vector with a defined (consistent) parallel storage type.  A bare
-- GridFunction(approxSpace) has none: element-wise ops (VecHadamardProd, VecLog,
-- VecExp) keep the destination's type, and a later VecScaleAdd then fails in parallel
-- ("storage masks are incompatible").  Equivalent of the standalone's solution:clone().
function ConsistentVector()
    local g = GridFunction(approxSpace)
    g:set(0.0)
    g:set_consistent_storage_type()
    return g
end

-- 1 on the given field DoFs of the given subsets, 0 elsewhere
function Indicator(field, subsets)
    local g = ConsistentVector()
    g:set(0.0)
    Interpolate(1.0, g, field, subsets)
    g:set_consistent_storage_type()
    return g
end

-- Convective outflow c (u.n) on open boundaries
function MakeOutflow(field, velocityData, valueData, boundary, volume)
    local flux = ScaleAddLinkerVector()
    flux:add(valueData, velocityData)
    local neumann = NeumannBoundary(field, "fv1")
    neumann:add(flux, boundary, volume)
    return neumann
end

-- Solute influx with the inlet water of nephron i: the same FV1 flux as the water
-- inflow of NavierStokesInflow, times c_inlet (feeds the TripleJunction rim boxes)
function MakeInletInflow(field, concentration, i)
    local flux = ScaleAddLinkerVector()
    flux:add(ConstUserNumber(concentration), inletVelocityData[i])
    local neumann = NeumannBoundary(field, "fv1")
    neumann:add(flux, "Inlet_" .. i, "Lumen_" .. i)
    return neumann
end

-- Passive leak source -> target.  Linear: J = P (c_s - c_t).  GHK at fixed potentials
-- (v = phi_t - phi_s, k = zF/RT): J = A (c_s - e^{kv} c_t), A = -P k v / (1 - e^{kv})
function MakeLeak(sourceField, targetField, permeability, soluteKey,
                  sourceCompartment, targetCompartment)
    local leak = Leak({sourceField, targetField})
    local kv = valency[soluteKey] * faradayConstant / (gasConstant * temperature) *
        (compartmentPotential[targetCompartment] - compartmentPotential[sourceCompartment])
    if not ghkLeak[soluteKey] or math.abs(kv) < 1.0e-12 then
        leak:set_permeability(permeability)
    else
        local ghkPermeability = -permeability * kv / (1.0 - math.exp(kv))
        leak:set_permeability(ghkPermeability)
        leak:set_scale_input(1, math.exp(kv))
    end
    return leak
end

-- Solvent drag: Leak with the target input scaled to 0, flux (1 - sigma) c_source J_v
function MakeDrag(sourceField, targetField, sigma, boundary, densityData)
    local drag = Leak({sourceField, targetField})
    drag:set_permeability(1.0 - sigma)
    drag:set_scale_input(1, 0.0)
    local disc = MembraneTransportFV1(boundary, drag)
    disc:set_density_function(densityData)
    return disc
end

-- Box area per boundary node [mm^2] of the FV1 boundary faces on the Membrane side
function NodalBoundaryArea(boundary, indicator)
    local neumann = NeumannBoundary("p_darcy_scaled", "fv1")
    neumann:add(1.0, boundary, membraneSubsets)
    local disc = DomainDiscretization(approxSpace)
    disc:add(neumann)
    local zero = ConsistentVector()
    zero:set(0.0)
    local area = ConsistentVector()
    area:set(0.0)
    disc:assemble_defect(area, zero)
    if VecProd(area, indicator) < 0.0 then VecScaleAssign(area, -1.0, area) end
    local total = VecProd(area, indicator)
    area:enforce_consistent_type()
    return area, total
end

-- Membrane water flux J_v [mm/s] per Apical/Basolateral node: consistent FE boundary flux
-- of the Membrane Darcy block / node area, split into forward and backward parts.
-- waterFlux[side][i] [mm^3/s] per nephron; apical: lumen -> cell, basolateral: cell -> Inter
function UpdateWaterFlux(currentSolution)
    local R = waterFluxResidual
    R:set(0.0)
    waterFluxDisc:assemble_defect(R, currentSolution)
    for i = 1, 2 do
        waterFlux.apical[i] = VecProd(R, waterIndicator.apical[i])
        waterFlux.basolateral[i] = -VecProd(R, waterIndicator.basolateral[i])
    end
    R:enforce_consistent_type()
    local denom, logv, absJ = waterWork[1], waterWork[2], waterWork[3]
    for _, side in ipairs({"apical", "basolateral"}) do
        local ind = waterIndicator[side].all
        local J = waterFluxDensity[side].forward
        VecScaleAdd2(denom, 1.0, waterOnes, -1.0, ind)
        VecScaleAdd2(denom, 1.0, denom, 1.0, waterArea[side])
        VecLog(logv, denom)
        VecScaleAssign(logv, -1.0, logv)
        VecExp(denom, logv)
        VecHadamardProd(J, R, denom)
        VecHadamardProd(J, J, ind)
        if side == "basolateral" then VecScaleAssign(J, -1.0, J) end
        VecHadamardProd(absJ, J, J)
        VecScaleAdd2(absJ, 1.0, absJ, 1.0e-300, waterOnes)
        VecLog(logv, absJ)
        VecScaleAssign(logv, 0.5, logv)
        VecExp(absJ, logv)
        local backward = waterFluxDensity[side].backward
        VecScaleAdd2(backward, 0.5, absJ, -0.5, J)
        VecScaleAdd2(J, 0.5, absJ, 0.5, J)
        J:set_consistent_storage_type()
        backward:set_consistent_storage_type()
    end
end

-- Iterative GMG coarse-level solver (no direct solver), solved tightly so the outer
-- Krylov method sees an essentially fixed preconditioner.  ILUT(1e-4), not ILU: the
-- Galerkin coarse operator gets harder with each refinement, and ILU needed up to 907
-- BiCGStab steps per call at two-nephron r1 and exceeded the 2000-step cap at r2
-- (docs/TWO_NEPHRON_FLOW_TRANSPORT_2026-11-29.md)
function FlowCoarseSolver()
    return {
        type = "bicgstab",
        precond = ILUT(1.0e-4),     -- [ILUT(threshold), {type = "ilu"}]
        convCheck = {type = "standard", iterations = 2000, absolute = 1.0e-14,
                     reduction = 1.0e-10, verbose = false}
    }
end

-- Iterative GMG coarse-level solver of the transport block (no direct solver)
function IterativeCoarseSolver()
    return {
        type = "bicgstab",
        precond = {type = "ilu"},
        convCheck = {type = "standard", iterations = 2000, absolute = 1.0e-14,
                     reduction = 1.0e-10, verbose = false}
    }
end

-- Discrete solute budget.  Lumped FV1 mass M = sum |box_i| c_i.  With R the spatial
-- residual of the transport discs of the step just solved:
--   inflow = -sum(inlet Neumann rows) + sum_{Inlet nodes} R
--   outlet =  sum(outlet Neumann rows),  outer = -sum_{OuterWall nodes} R
--   dM/dt  = inflow - outlet - outer
-- Per nephron i: inflow_i, outlet_i, lumen and cell masses (the Inter is shared).
function SoluteBudget(currentSolution, oldSeries, stepDt)
    local budget = {}
    diagDefect:set(0.0)
    massDisc:assemble_defect(diagDefect, currentSolution)
    for _, s in ipairs(soluteOrder) do
        local ind = indicators[s]
        local b = {mass = VecProd(diagDefect, ind.all),
                   massInter = VecProd(diagDefect, ind.inter),
                   massLumen = {}, massMembrane = {}}
        for i = 1, 2 do
            b.massLumen[i] = VecProd(diagDefect, ind.lumen[i])
            b.massMembrane[i] = VecProd(diagDefect, ind.membrane[i])
        end
        budget[s] = b
    end
    if oldSeries == nil then return budget end

    for _, s in ipairs(soluteOrder) do
        local b, ind = budget[s], indicators[s]
        b.dragApical, b.dragBasolateral = {0.0, 0.0}, {0.0, 0.0}
        for side, d in pairs(dragBudgetDisc[s]) do
            diagDefect:set(0.0)
            d:assemble_defect(diagDefect, currentSolution)
            for i = 1, 2 do
                if side == "apical" then
                    b.dragApical[i] = VecProd(diagDefect, ind.lumen[i])
                else
                    b.dragBasolateral[i] = VecProd(diagDefect, ind.membrane[i])
                end
            end
        end
    end

    diagDefect:set(0.0)
    budgetTimeDisc:prepare_step(oldSeries, stepDt)
    budgetTimeDisc:assemble_defect(diagDefect, currentSolution)
    for _, s in ipairs(soluteOrder) do
        local b, ind = budget[s], indicators[s]
        b.inletDirichlet = {}
        for i = 1, 2 do b.inletDirichlet[i] = VecProd(diagDefect, ind.inlet[i]) / stepDt end
        b.outer = -VecProd(diagDefect, ind.outer) / stepDt
    end

    diagDefect:set(0.0)
    inletNeumannDisc:assemble_defect(diagDefect, currentSolution)
    for _, s in ipairs(soluteOrder) do
        local b, ind = budget[s], indicators[s]
        b.inflow = {}
        for i = 1, 2 do
            b.inflow[i] = b.inletDirichlet[i] - VecProd(diagDefect, ind.lumen[i])
        end
    end

    diagDefect:set(0.0)
    outletNeumannDisc:assemble_defect(diagDefect, currentSolution)
    for _, s in ipairs(soluteOrder) do
        local b, ind = budget[s], indicators[s]
        b.outlet = {}
        for i = 1, 2 do b.outlet[i] = VecProd(diagDefect, ind.lumen[i]) end
    end
    return budget
end

-- Positivity at vertex DoFs
function CheckBounds(currentSolution)
    local ok = true
    for _, s in ipairs(soluteOrder) do
        for _, compartment in ipairs(compartmentOrder) do
            local field = transportFields[s][compartment]
            if not CheckGFValuesWithinBounds(currentSolution, field, 0.0, 1.0e6) then
                print("POSITIVITY FAILED: " .. field)
                ok = false
            end
        end
    end
    return ok
end

-- Serial runs write no .pvtu; write one so every run has the same top-level files
function WriteSerialPVTU(prefix, step, time)
    if ProcRank() ~= 0 or NumProcs() ~= 1 then return end
    local file = io.open(string.format("%s_t%04d.pvtu", prefix, step), "w")
    if file == nil then return end
    local basename = prefix:match("([^/]+)$")
    file:write('<?xml version="1.0"?>\n<VTKFile type="PUnstructuredGrid" ',
               'version="0.1" byte_order="LittleEndian">\n')
    file:write(string.format('  <Time timestep="%.17g"/>\n', time))
    file:write('  <PUnstructuredGrid GhostLevel="0">\n    <PPoints>',
               '<PDataArray type="Float32" NumberOfComponents="3"/></PPoints>\n',
               '    <PPointData>\n')
    for _, s in ipairs(soluteOrder) do
        file:write(string.format('      <PDataArray type="Float32" Name="%s" ' ..
            'NumberOfComponents="1"/>\n', soluteLabel[s]))
    end
    file:write('    </PPointData>\n    <PCellData><PDataArray type="Float32" ',
               'Name="velocity_mm_s" NumberOfComponents="3"/></PCellData>\n')
    file:write(string.format('    <Piece Source="%s_t%04d.vtu"/>\n', basename, step))
    file:write('  </PUnstructuredGrid>\n</VTKFile>\n')
    file:close()
end

function WriteCompartmentPVD(prefix)
    if ProcRank() ~= 0 then return end
    local file = io.open(prefix .. ".pvd", "w")
    if file == nil then return end
    local basename = prefix:match("([^/]+)$")
    file:write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1" ',
               'byte_order="LittleEndian">\n  <Collection>\n')
    for step = 0, lastOutputStep do
        if outputTimes[step] ~= nil then
            file:write(string.format('    <DataSet timestep="%.17g" group="" ' ..
                'part="0" file="%s_t%04d.pvtu"/>\n', outputTimes[step], basename, step))
        end
    end
    file:write('  </Collection>\n</VTKFile>\n')
    file:close()
end

function WriteTransportOutput(currentSolution, step, time)
    for _, c in ipairs(compartmentOutputs) do
        local prefix = outputName .. "_" .. c.name
        c.writer:print_subsets(prefix, currentSolution, c.subset, step, time)
        WriteSerialPVTU(prefix, step, time)
    end
    outputTimes[step] = time
    lastOutputStep = math.max(lastOutputStep, step)
    for _, c in ipairs(compartmentOutputs) do
        WriteCompartmentPVD(outputName .. "_" .. c.name)
    end
end

-- Cumulative reabsorption [pmol] per nephron; reabsorbed = apical / inflow
function PrintReabsorption(time, budget)
    for i = 1, 2 do
        print(string.format(
            "REABSORPTION t=%.6g s nephron %d water: Apical %.6e mm^3 (%.4f%% of Q), " ..
            "Basolateral %.6e mm^3", time, i, cumulativeWater.apical[i],
            100.0 * waterFlux.apical[i] / inletFlowRate, cumulativeWater.basolateral[i]))
        for _, s in ipairs(soluteOrder) do
            local c, b = cumulative[s][i], budget[s]
            print(string.format(
                "REABSORPTION t=%.6g s nephron %d %-4s [pmol] in=%.6e outlet=%.6e " ..
                "apical=%.6e (drag %.6e) basolateral=%.6e (drag %.6e) reabsorbed=%.3f%% " ..
                "| stored lumen=%.6e cell=%.6e",
                time, i, soluteLabel[s], c.inflow, c.outlet, c.apical, c.apicalDrag,
                c.basolateral, c.basolateralDrag,
                100.0 * c.apical / math.max(c.inflow, 1.0e-30),
                1000.0 * b.massLumen[i], 1000.0 * b.massMembrane[i]))
        end
    end
    for _, s in ipairs(soluteOrder) do
        print(string.format("REABSORPTION t=%.6g s shared Inter %-4s [pmol] bath=%.6e " ..
            "stored inter=%.6e", time, soluteLabel[s], cumulativeBath[s],
            1000.0 * budget[s].massInter))
    end
end

-- Budget, bookkeeping, positivity and output after each step
function TransportStepCallback(step, time, currentDt, current, oldSeries)
    local budget = SoluteBudget(current, oldSeries, currentDt)
    for _, s in ipairs(soluteOrder) do
        local b = budget[s]
        local inflow = b.inflow[1] + b.inflow[2]
        local outlet = b.outlet[1] + b.outlet[2]
        local rate = (b.mass - previousBudget[s].mass) / currentDt
        local net = inflow - outlet - b.outer
        local scale = math.max(math.abs(inflow), math.abs(outlet), math.abs(b.outer), 1.0e-30)
        local errorPercent = 100.0 * math.abs(rate - net) / scale
        maxBalanceErrorPercent = math.max(maxBalanceErrorPercent, errorPercent)
        print(string.format(
            "BUDGET step=%d t=%.6g %s: mass=%.10e dM/dt=%.6e in=%.6e outlet=%.6e " ..
            "outer=%.6e balance_err=%.3e%%",
            step, time, soluteLabel[s], b.mass, rate, inflow, outlet, b.outer, errorPercent))
    end

    -- 1 mM mm^3 = 1 nmol = 1000 pmol
    local w = 1000.0 * currentDt
    for i = 1, 2 do
        cumulativeWater.apical[i] = cumulativeWater.apical[i] + waterFlux.apical[i] * currentDt
        cumulativeWater.basolateral[i] = cumulativeWater.basolateral[i]
            + waterFlux.basolateral[i] * currentDt
    end
    for _, s in ipairs(soluteOrder) do
        local b, o = budget[s], previousBudget[s]
        cumulativeBath[s] = cumulativeBath[s] + w * b.outer
        for i = 1, 2 do
            local c = cumulative[s][i]
            local apical = b.inflow[i] - b.outlet[i] - (b.massLumen[i] - o.massLumen[i]) / currentDt
            local basolateral = apical - (b.massMembrane[i] - o.massMembrane[i]) / currentDt
            c.inflow = c.inflow + w * b.inflow[i]
            c.outlet = c.outlet + w * b.outlet[i]
            c.apical = c.apical + w * apical
            c.apicalDrag = c.apicalDrag + w * b.dragApical[i]
            c.basolateral = c.basolateral + w * basolateral
            c.basolateralDrag = c.basolateralDrag + w * b.dragBasolateral[i]
            if ProcRank() == 0 then
                reabsorptionFile:write(string.format(
                    "%.6g,%d,%s,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e," ..
                    "%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                    time, i, soluteLabel[s],
                    1000.0 * b.inflow[i], 1000.0 * b.outlet[i], 1000.0 * apical,
                    1000.0 * b.dragApical[i], 1000.0 * basolateral,
                    1000.0 * b.dragBasolateral[i],
                    c.inflow, c.outlet, c.apical, c.apicalDrag, c.basolateral,
                    c.basolateralDrag))
            end
        end
        if ProcRank() == 0 then
            reabsorptionFile:write(string.format("%.6g,inter,%s,bath_rate_pmol_s=%.10e," ..
                "cum_bath_pmol=%.10e\n", time, soluteLabel[s], 1000.0 * b.outer,
                cumulativeBath[s]))
        end
    end
    if ProcRank() == 0 then reabsorptionFile:flush() end

    if step % outputEverySteps == 0 or step == numSteps then
        PrintReabsorption(time, budget)
    end
    previousBudget = budget
    if not CheckBounds(current) then positivityFailed = true end
    if step % outputEverySteps == 0 or step == numSteps then
        WriteTransportOutput(current, step, time)
    end
end

-- Transport Jacobian at the current (held) flow, and its GMG
function SetupTransportSolver()
    timeDisc:assemble_jacobian(transportJacobian, solution, gridLevel)
    if not transportLinearSolver:init(transportJacobian, solution) then
        print("Transport linear solver init failed")
        exit()
    end
end

------------------------------------------------------------------------------------------
-- Discretization
------------------------------------------------------------------------------------------

print("Two-nephron quasi-steady flow (FE Darcy) and multispecies transport")
print("Grid: " .. gridName)
print("Refinements: " .. numRefs)
print("MPI processes: " .. NumProcs())
print(string.format("Inlet: Q=%.6e mm^3/s per nephron, R=%.6e mm, u_mean=%.6e mm/s",
    inletFlowRate, inletRadius, meanInletVelocity))
for i = 1, 2 do
    print(string.format("Inlet %d: centre (%.6f, %.6f, %.6f) mm, direction (%g, %g, %g)", i,
        inletCenters[i][1], inletCenters[i][2], inletCenters[i][3],
        inletDirections[i][1], inletDirections[i][2], inletDirections[i][3]))
end
print(string.format("OuterWall %.6e mm^2/s^2 (%.1f Pa)", outerKinematicPressure,
    outerKinematicPressure * 1.0e-3))
print(string.format("Flow solver: %s + GMG %s-cycle, %d pre / %d post smoothing steps, %s coarse solve",
    linSolver == "gmres" and string.format("GMRES(%d)", gmresRestart) or "BiCGStab",
    cycleType, preSmooth, postSmooth, baseSolverChoice))
print(string.format("Transport: 0 to %.6g s, dt=%.6g s, output every %d steps",
    endTime, dt, outputEverySteps))
for _, s in ipairs(soluteOrder) do
    print(string.format("%s: inlet=%.6g cell0=%.6g inter0=%.6g bath=%.6g mM; D=%.6g mm^2/s; " ..
        "Papical=%.6g Pbaso=%.6g mm/s", soluteLabel[s], inletConcentration[s],
        cellInitial[s], interInitial[s], outerWallBath[s], diffusion[s],
        apicalPermeability[s], basolateralPermeability[s]))
end

--------------------------------------------------------------------------------
-- Domain and approximation space
--------------------------------------------------------------------------------

dom = Domain()
dom:create_additional_subset_handler("projSH")
LoadDomain(dom, gridName)

balancer.firstDistLvl = firstDistributionLevel
balancer.parametersParsed = true
print("Refining and distributing...")
balancer.RefineAndRebalanceDomain(dom, numRefs)
print(dom:domain_info():to_string())

lumenSubsets    = BothNephrons({"Lumen"})
membraneSubsets = BothNephrons({"Membrane"})
apicalSubsets   = BothNephrons({"Apical"})
outletSubsets   = BothNephrons({"Outlet"})
allSubsets = "Inter,OuterWall," .. BothNephrons({"Lumen", "Membrane", "Apical",
    "Basolateral", "MembraneWall", "Inlet", "Outlet", "TripleJunction"})
velocitySubsets = BothNephrons({"Lumen", "Apical", "Inlet", "Outlet", "TripleJunction"})
stokesPressureSubsets = BothNephrons({"Lumen", "Membrane", "Apical", "Basolateral",
    "MembraneWall", "Inlet", "Outlet", "TripleJunction"})

-- One concentration field per solute and compartment; the shared Inter has one field
-- per solute for both nephrons
compartmentOrder = {"lumen", "membrane", "inter"}
compartmentSubsetNames = {
    lumen    = {"Lumen", "Apical", "Inlet", "Outlet", "TripleJunction"},
    membrane = {"Membrane", "Apical", "Basolateral", "MembraneWall", "TripleJunction"},
}
transportFieldSubsets = {
    lumen    = BothNephrons(compartmentSubsetNames.lumen),
    membrane = BothNephrons(compartmentSubsetNames.membrane),
    inter    = "Inter,OuterWall," .. BothNephrons({"Basolateral"}),
}
nephronFieldSubsets = {lumen = {}, membrane = {}}
for i = 1, 2 do
    nephronFieldSubsets.lumen[i] = OneNephron(compartmentSubsetNames.lumen, i)
    nephronFieldSubsets.membrane[i] = OneNephron(compartmentSubsetNames.membrane, i)
end
compartmentVolume = {lumen = lumenSubsets, membrane = membraneSubsets, inter = "Inter"}

approxSpace = ApproximationSpace(dom)
approxSpace:add_fct("u,v,w", "Lagrange", 1, velocitySubsets)
approxSpace:add_fct("p_stokes", "Lagrange", 1, stokesPressureSubsets)
approxSpace:add_fct("p_darcy_scaled", "Lagrange", 1, allSubsets)
transportFields = {}
for _, s in ipairs(soluteOrder) do
    transportFields[s] = {}
    for _, compartment in ipairs(compartmentOrder) do
        local field = s .. "_" .. compartment
        transportFields[s][compartment] = field
        approxSpace:add_fct(field, "Lagrange", 1, transportFieldSubsets[compartment])
    end
end
approxSpace:init_levels()
approxSpace:init_top_surface()
approxSpace:print_statistic()

--------------------------------------------------------------------------------
-- Flow equations (Stokes in Lumen_i, Darcy in Membrane_i and Inter)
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
stokesEq:set_velocity_ip_explicit(true)     -- velocity_ip is a one-way transport coefficient

darcyMembraneEq = ConvectionDiffusionFE("p_darcy_scaled", membraneSubsets)
darcyMembraneEq:set_mass_scale(0.0)
darcyMembraneEq:set_diffusion(membranePermeability / kinematicViscosity * pressureScale)

darcyInterEq = ConvectionDiffusionFE("p_darcy_scaled", "Inter")
darcyInterEq:set_mass_scale(0.0)
darcyInterEq:set_diffusion(interPermeability / kinematicViscosity * pressureScale)

-- Inlets: parabolic velocity profiles
stokesInlet = NavierStokesInflow(stokesEq)
stokesInlet:add("InletVelocity1", "Inlet_1")
stokesInlet:add("InletVelocity2", "Inlet_2")

-- Outlets: no normal viscous stress; the outlet pressure enters as traction
stokesOpenBoundary = NavierStokesNoNormalStressOutflow(stokesEq)
stokesOpenBoundary:add(outletSubsets)

-- Lumen rims: no slip
stokesRim = NavierStokesWall(stokesEq)
stokesRim:add(BothNephrons({"TripleJunction"}))

-- Apical: BJS tangential friction and normal impedance
stokesBJS = NavierStokesWSBCFV1(stokesEq)
stokesBJS:add(apicalSubsets)
stokesBJS:set_sliding_factor(bjsAlpha * kinematicViscosity / math.sqrt(bjsPermeability))
stokesBJS:set_sliding_limit(0.0)
stokesBJS:set_normal_factor(normalImpedance)

-- OuterWall: fixed interstitial pressure
darcyOuterPressure = DirichletBoundary()
darcyOuterPressure:add(outerKinematicPressure / pressureScale, "p_darcy_scaled", "OuterWall")

-- Inactive pressures: Darcy inside the lumens, Stokes outside them
inactiveDarcy = DirichletBoundary()
inactiveDarcy:add(0.0, "p_darcy_scaled", BothNephrons({"Lumen", "Inlet", "Outlet"}))
inactiveStokes = DirichletBoundary()
inactiveStokes:add(0.0, "p_stokes", BothNephrons({"Membrane", "Basolateral", "MembraneWall"}))

-- Apical: pressure continuity, one constraint per nephron (merges the flux rows)
pressureTraces = {}
for i = 1, 2 do
    pressureTraces[i] = PressureTraceConstraint("p_stokes", "p_darcy_scaled",
        "Apical_" .. i .. ",TripleJunction_" .. i)
    pressureTraces[i]:set_pressure_scale(pressureScale)
end

-- Apical normal traction = Darcy pressure (used in AddFlowSystem)
darcyPressure = pressureScale * darcyMembraneEq:value()

-- Steady flow: every concentration fixed at zero
steadyTransportBoundary = DirichletBoundary()
for _, s in ipairs(soluteOrder) do
    for _, compartment in ipairs(compartmentOrder) do
        steadyTransportBoundary:add(0.0, transportFields[s][compartment],
                                    transportFieldSubsets[compartment])
    end
end

steadyFlowDisc = DomainDiscretization(approxSpace)
AddFlowSystem(steadyFlowDisc)
steadyFlowDisc:add(steadyTransportBoundary)
steadyFlowDisc:add(OneSideP1Constraints())

-- Flow block per time step: the same system, concentrations held at current values
concentrationHold = DirichletBoundary()
for _, s in ipairs(soluteOrder) do
    for _, compartment in ipairs(compartmentOrder) do
        concentrationHold:add(transportFields[s][compartment], transportFieldSubsets[compartment])
    end
end
flowStepDisc = DomainDiscretization(approxSpace)
AddFlowSystem(flowStepDisc)
flowStepDisc:add(concentrationHold)
flowStepDisc:add(OneSideP1Constraints())

--------------------------------------------------------------------------------
-- Transport equations (Na, K, Cl, urea in lumen, membrane, shared inter)
--------------------------------------------------------------------------------

-- Convective velocities: the face fluxes of the flow discretization
compartmentVelocity = {
    lumen    = stokesEq:velocity_ip(),
    membrane = MakeDarcyTransportVelocity(darcyMembraneEq, membranePermeability),
    inter    = MakeDarcyTransportVelocity(darcyInterEq, interPermeability),
}
inletVelocityData = {LuaUserVector("InletVelocity1"), LuaUserVector("InletVelocity2")}

-- Membrane water flux fields for solvent drag (filled by UpdateWaterFlux)
waterFluxEq = ConvectionDiffusionFE("p_darcy_scaled", membraneSubsets)
waterFluxEq:set_mass_scale(0.0)
waterFluxEq:set_diffusion(membranePermeability / kinematicViscosity * pressureScale)
waterFluxDisc = DomainDiscretization(approxSpace)
waterFluxDisc:add(waterFluxEq)

waterIndicator = {
    apical = {all = Indicator("p_darcy_scaled", BothNephrons({"Apical", "TripleJunction"}))},
    basolateral = {all = Indicator("p_darcy_scaled", BothNephrons({"Basolateral"}))},
}
for i = 1, 2 do
    waterIndicator.apical[i] = Indicator("p_darcy_scaled", OneNephron({"Apical", "TripleJunction"}, i))
    waterIndicator.basolateral[i] = Indicator("p_darcy_scaled", "Basolateral_" .. i)
end
waterArea, waterAreaTotal = {}, {}
waterArea.apical, waterAreaTotal.apical = NodalBoundaryArea(apicalSubsets, waterIndicator.apical.all)
waterArea.basolateral, waterAreaTotal.basolateral = NodalBoundaryArea(
    BothNephrons({"Basolateral"}), waterIndicator.basolateral.all)
waterOnes = ConsistentVector()
waterOnes:set(1.0)
waterOnes:set_consistent_storage_type()
waterWork = {ConsistentVector(), ConsistentVector(), ConsistentVector()}
waterFluxResidual = ConsistentVector()
waterFlux = {apical = {0.0, 0.0}, basolateral = {0.0, 0.0}}
waterFluxDensity, waterFluxData = {}, {}
for _, side in ipairs({"apical", "basolateral"}) do
    waterFluxDensity[side] = {forward = ConsistentVector(), backward = ConsistentVector()}
    waterFluxData[side] = {}
    for _, direction in ipairs({"forward", "backward"}) do
        waterFluxDensity[side][direction]:set(0.0)
        waterFluxData[side][direction] = VertexGridFunctionNumberData(
            waterFluxDensity[side][direction], "p_darcy_scaled")
    end
end

solution = GridFunction(approxSpace)
outletVelocity = ExplicitGridFunctionVector(solution, "u,v,w")

-- Transport block: flow DoFs held; flow discs only export the velocities
flowHold = DirichletBoundary()
HoldFields(flowHold, {"u", "v", "w"}, velocitySubsets)
HoldFields(flowHold, {"p_stokes"}, stokesPressureSubsets)
HoldFields(flowHold, {"p_darcy_scaled"}, allSubsets)

transportDisc = DomainDiscretization(approxSpace)
AddFlowExporters(transportDisc)
transportDisc:add(flowHold)
transportEquations = {}
for _, s in ipairs(soluteOrder) do
    local fields = transportFields[s]
    local eqs = {membraneDiscs = {}, dragDiscs = {apical = {}, basolateral = {}}}
    for _, compartment in ipairs(compartmentOrder) do
        local eq = ConvectionDiffusionFV1(fields[compartment], compartmentVolume[compartment])
        eq:set_diffusion(diffusion[s])
        eq:set_velocity(compartmentVelocity[compartment])
        eq:set_upwind(FullUpwind())
        transportDisc:add(eq)
        eqs[compartment] = eq
    end

    -- Apical (lumen -> cell) and Basolateral (cell -> shared Inter) leaks
    if apicalPermeability[s] > 0.0 then
        local apical = MembraneTransportFV1(apicalSubsets, MakeLeak(fields.lumen,
            fields.membrane, apicalPermeability[s], s, "lumen", "membrane"))
        apical:set_density_function(1.0)
        eqs.membraneDiscs[#eqs.membraneDiscs + 1] = apical
    end
    if basolateralPermeability[s] > 0.0 then
        local basolateral = MembraneTransportFV1(BothNephrons({"Basolateral"}), MakeLeak(
            fields.membrane, fields.inter, basolateralPermeability[s], s, "membrane", "inter"))
        basolateral:set_density_function(1.0)
        eqs.membraneDiscs[#eqs.membraneDiscs + 1] = basolateral
    end

    -- Solvent drag (forward: with the water, backward: water flowing back)
    for _, d in ipairs({
        {"apical", apicalSubsets, fields.lumen, fields.membrane, reflectionApical[s]},
        {"basolateral", BothNephrons({"Basolateral"}), fields.membrane, fields.inter,
         reflectionBasolateral[s]}}) do
        local side, boundary, inner, outer, sigma = d[1], d[2], d[3], d[4], d[5]
        if sigma < 1.0 then
            local forward = MakeDrag(inner, outer, sigma, boundary, waterFluxData[side].forward)
            local backward = MakeDrag(outer, inner, sigma, boundary, waterFluxData[side].backward)
            eqs.dragDiscs[side] = {forward, backward}
            eqs.membraneDiscs[#eqs.membraneDiscs + 1] = forward
            eqs.membraneDiscs[#eqs.membraneDiscs + 1] = backward
        end
    end
    for _, disc in ipairs(eqs.membraneDiscs) do transportDisc:add(disc) end

    -- Inlets: solute influx with the inlet water; Outlets: convective outflow c (u.n)
    eqs.neumannDiscs = {
        MakeInletInflow(fields.lumen, inletConcentration[s], 1),
        MakeInletInflow(fields.lumen, inletConcentration[s], 2),
        MakeOutflow(fields.lumen, outletVelocity, eqs.lumen:value(), outletSubsets, lumenSubsets)}
    for _, neumann in ipairs(eqs.neumannDiscs) do transportDisc:add(neumann) end
    transportEquations[s] = eqs
end

-- Basolateral Na/K pump (cell -> shared Inter)
pumpDiscs = {}
if pumpEnabled then
    naKPump = NaKPump({transportFields.na.membrane, transportFields.na.inter,
                       transportFields.k.membrane, transportFields.k.inter})
    naKPump:set_max_flux(pumpMaxCycleFlux)
    naKPump:set_k_na(pumpKNa)
    naKPump:set_k_k(pumpKK)
    pumpDiscs[1] = MembraneTransportFV1(BothNephrons({"Basolateral"}), naKPump)
    pumpDiscs[1]:set_density_function(1.0)
    transportDisc:add(pumpDiscs[1])
end

-- Inlets: inlet concentration.  OuterWall: fixed bath concentration (the Darcy pressure
-- is Dirichlet there, so water leaves through those boxes)
concentrationBoundary = DirichletBoundary()
for _, s in ipairs(soluteOrder) do
    concentrationBoundary:add(inletConcentration[s], transportFields[s].lumen,
                              BothNephrons({"Inlet"}))
    concentrationBoundary:add(outerWallBath[s], transportFields[s].inter, "OuterWall")
end
transportDisc:add(concentrationBoundary)
transportDisc:add(OneSideP1Constraints())

------------------------------------------------------------------------------------------
-- Solver
------------------------------------------------------------------------------------------

-- Flow: BiCGStab (or GMRES) + GMG (RAP, Uzawa with line Gauss-Seidel on the velocity,
-- ILU on the pressure Schur complement approximated by the pressure mass matrix)
lineGS = LineGaussSeidel(approxSpace)
lineGS:set_num_steps(1, 1, 1, 1, 1, 1)

pressureILU = ILU()
pressureILU:set_damp(1.0)
pressureILU:set_inversion_eps(1.0e-30)

schurMassEq = ConvectionDiffusionFV1("p_stokes", lumenSubsets)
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

flowSolverDesc = {
    type = linSolver,                   -- -linSolver: ["bicgstab", "gmres"]; gmres built below
    precond = {
        type       = "gmg",             -- ["gmg", "ilu", "ilut", "jac", "gs", "sgs"]
        approxSpace    = approxSpace,
        discretization = steadyFlowDisc,
        rap        = true,              -- Galerkin coarse operators
        smoother   = uzawa,             -- ["ilu", "ilut", "jac", "gs", "sgs"] or a Lua smoother object
        cycle      = cycleType,         -- -cycle: ["V", "F", "W"]
        preSmooth  = preSmooth,         -- -preSmooth
        postSmooth = postSmooth,        -- -postSmooth
        baseSolver = baseSolverChoice == "superlu" and "superlu" or FlowCoarseSolver(),  -- -baseSolver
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
        absolute   = 1.0e-14,           -- absolute defect to be reached
        reduction  = 1.0e-8,            -- defect reduction to be reached
        verbose    = true
    }
}

util.solver.defaults.approxSpace = approxSpace
if linSolver == "gmres" then
    -- util.solver hard-codes GMRES(5); build GMRES(gmresRestart) directly
    flowSolver = GMRES(gmresRestart)
    flowSolver:set_preconditioner(util.solver.CreatePreconditioner(flowSolverDesc.precond))
    flowSolver:set_convergence_check(util.solver.CreateConvCheck(flowSolverDesc.convCheck))
else
    flowSolver = util.solver.CreateLinearSolver(flowSolverDesc)
end

-- Flow block per step: solved when its defect exceeds 1e-8 of the steady initial defect
flowStepConv = ConvCheck(400, 1.0e-14, 1.0e-8, false)

-- Transport: backward Euler; BiCGStab + GMG (RAP, ILU smoother, iterative coarse solve).
-- The pump makes the block nonlinear: defect correction with a reused Jacobian,
-- rebuilt when a step needed more than jacobianRebuildCorrections corrections.
timeDisc = ThetaTimeStep(transportDisc, 1.0)

transportLinearSolver = util.solver.CreateSolver({
    type = "bicgstab",                  -- ["bicgstab", "gmres", "cg", "linear"]
    precond = {
        type       = "gmg",             -- ["gmg", "ilu", "ilut", "jac", "gs", "sgs"]
        approxSpace    = approxSpace,
        discretization = timeDisc,
        rap        = true,
        smoother   = {type = "ilu", overlap = true},  -- ["ilu", "ilut", "jac", "gs", "sgs"]
        cycle      = "V",               -- ["V", "F", "W"]
        preSmooth  = 3,
        postSmooth = 3,
        transfer   = "std",
        baseLevel  = 0,
        baseSolver = IterativeCoarseSolver(),
    },
    convCheck = {
        type       = "standard",
        iterations = 200,               -- maximum number of iterations
        absolute   = 1.0e-14,           -- absolute defect to be reached
        reduction  = 1.0e-10,           -- defect reduction to be reached
        verbose    = false
    },
})
transportDefectAbsolute    = 1.0e-10    -- transport defect to be reached per step
transportMaxCorrections    = 10         -- maximum defect corrections per step
jacobianRebuildCorrections = 2          -- rebuild J after a step with more corrections

------------------------------------------------------------------------------------------
-- Output
------------------------------------------------------------------------------------------

-- Compartment VTK output: Lumen (both lumens), Membrane (both cells), Inter (shared)
outputTimes = {}
lastOutputStep = 0
compartmentOutputs = {}
for _, compartment in ipairs(compartmentOrder) do
    local writer = VTKOutput()
    writer:clear_selection()
    for _, s in ipairs(soluteOrder) do
        writer:select(transportFields[s][compartment], soluteLabel[s])
    end
    writer:select_element(compartmentVelocity[compartment], "velocity_mm_s")
    compartmentOutputs[#compartmentOutputs + 1] = {
        name = compartment, subset = compartmentVolume[compartment], writer = writer}
end

-- Budget discretizations: lumped mass, stationary transport residual, inlet and outlet rows
massDisc = DomainDiscretization(approxSpace)
stationaryDisc = DomainDiscretization(approxSpace)
inletNeumannDisc = DomainDiscretization(approxSpace)
outletNeumannDisc = DomainDiscretization(approxSpace)
AddFlowExporters(stationaryDisc)
for _, s in ipairs(soluteOrder) do
    local fields = transportFields[s]
    for _, compartment in ipairs(compartmentOrder) do
        local m = ConvectionDiffusionFV1(fields[compartment], compartmentVolume[compartment])
        m:set_diffusion(0.0)
        m:set_reaction_rate(1.0)
        massDisc:add(m)
    end
    inletNeumannDisc:add(MakeInletInflow(fields.lumen, inletConcentration[s], 1))
    inletNeumannDisc:add(MakeInletInflow(fields.lumen, inletConcentration[s], 2))
    local outletValue = ConvectionDiffusionFV1(fields.lumen, lumenSubsets)
    outletValue:set_diffusion(0.0)
    outletNeumannDisc:add(outletValue)
    outletNeumannDisc:add(MakeOutflow(fields.lumen, outletVelocity, outletValue:value(),
                                      outletSubsets, lumenSubsets))
end
for _, pump in ipairs(pumpDiscs) do stationaryDisc:add(pump) end
for _, s in ipairs(soluteOrder) do
    local eqs = transportEquations[s]
    for _, compartment in ipairs(compartmentOrder) do stationaryDisc:add(eqs[compartment]) end
    for _, disc in ipairs(eqs.membraneDiscs) do stationaryDisc:add(disc) end
    for _, disc in ipairs(eqs.neumannDiscs) do stationaryDisc:add(disc) end
end
budgetTimeDisc = ThetaTimeStep(stationaryDisc, 1.0)

indicators = {}
for _, s in ipairs(soluteOrder) do
    local fields = transportFields[s]
    local all = ConsistentVector()
    all:set(0.0)
    for _, compartment in ipairs(compartmentOrder) do
        Interpolate(1.0, all, fields[compartment], transportFieldSubsets[compartment])
    end
    all:set_consistent_storage_type()
    indicators[s] = {all = all, outer = Indicator(fields.inter, "OuterWall"),
                     inter = Indicator(fields.inter, transportFieldSubsets.inter),
                     inlet = {}, lumen = {}, membrane = {}}
    for i = 1, 2 do
        indicators[s].inlet[i] = Indicator(fields.lumen, "Inlet_" .. i)
        indicators[s].lumen[i] = Indicator(fields.lumen, nephronFieldSubsets.lumen[i])
        indicators[s].membrane[i] = Indicator(fields.membrane, nephronFieldSubsets.membrane[i])
    end
end

dragBudgetDisc = {}
for _, s in ipairs(soluteOrder) do
    dragBudgetDisc[s] = {}
    for _, side in ipairs({"apical", "basolateral"}) do
        local discs = transportEquations[s].dragDiscs[side]
        if #discs > 0 then
            local d = DomainDiscretization(approxSpace)
            for _, disc in ipairs(discs) do d:add(disc) end
            dragBudgetDisc[s][side] = d
        end
    end
end
diagDefect = ConsistentVector()

-- Reabsorption time series [pmol/s, pmol]; one row per nephron and solute, plus the
-- shared-Inter bath flux
cumulativeWater = {apical = {0.0, 0.0}, basolateral = {0.0, 0.0}}
cumulative, cumulativeBath = {}, {}
for _, s in ipairs(soluteOrder) do
    cumulativeBath[s] = 0.0
    cumulative[s] = {}
    for i = 1, 2 do
        cumulative[s][i] = {inflow = 0.0, outlet = 0.0, apical = 0.0, apicalDrag = 0.0,
                            basolateral = 0.0, basolateralDrag = 0.0}
    end
end
reabsorptionFileName = outputName .. "_reabsorption.csv"
if ProcRank() == 0 then
    reabsorptionFile = io.open(reabsorptionFileName, "w")
    if reabsorptionFile == nil then
        print("Cannot create " .. reabsorptionFileName)
        exit()
    end
    reabsorptionFile:write(
        "time_s,nephron,solute,rate_in_pmol_s,rate_outlet_pmol_s,rate_apical_pmol_s," ..
        "rate_apical_drag_pmol_s,rate_basolateral_pmol_s,rate_basolateral_drag_pmol_s," ..
        "cum_in_pmol,cum_outlet_pmol,cum_apical_pmol,cum_apical_drag_pmol," ..
        "cum_basolateral_pmol,cum_basolateral_drag_pmol\n")
end

------------------------------------------------------------------------------------------
-- Initial conditions
------------------------------------------------------------------------------------------

-- Flow: the steady Stokes--Darcy solution
solution:set(0.0)
steadyFlowDisc:adjust_solution(solution)
solution:set_consistent_storage_type()
flowMatrix = AssembledLinearOperator(steadyFlowDisc)
rightHandSide = ConsistentVector()
steadyFlowDisc:assemble_linear(flowMatrix, rightHandSide)

flowDefect = ConsistentVector()
steadyFlowDisc:assemble_defect(flowDefect, solution)
flowInitialDefect = VecNorm(flowDefect)
flowStepTolerance = 1.0e-8 * flowInitialDefect

print("Solving steady flow...")
flowSolveStart = GetClockS()
flowSolver:init(flowMatrix, solution)
if not flowSolver:apply(solution, rightHandSide) then
    print("Flow solver failed")
    exit()
end
print(string.format("Flow solver time: %.3f s", GetClockS() - flowSolveStart))
solution:set_consistent_storage_type()

-- Exact assembled interface conservation per nephron (rows captured before the merge)
for i = 1, 2 do pressureTraces[i]:capture_next_interface_defect() end
steadyFlowDisc:assemble_defect(flowDefect, solution)
for i = 1, 2 do
    local sums = pressureTraces[i]:interface_defect_sums()
    local mismatchPercent = 100.0 * math.abs(sums[3]) /
        math.max(math.abs(sums[1]), math.abs(sums[2]), 1.0e-30)
    print(string.format("Nephron %d interface rows [mm^3/s]: Stokes=%.6e Darcy=%.6e " ..
        "(mismatch %.3g%%); reabsorbed %.4f%% of Q", i, sums[1], sums[2], mismatchPercent,
        100.0 * sums[2] / inletFlowRate))
    if mismatchPercent > interfaceConservationTolerancePercent then
        print("Interface conservation failed")
        exit()
    end
end
print("Steady flow stage complete")

-- Concentrations: inlet values in the lumens, cell and inter initial values
for _, s in ipairs(soluteOrder) do
    local fields = transportFields[s]
    Interpolate(inletConcentration[s], solution, fields.lumen, transportFieldSubsets.lumen)
    Interpolate(cellInitial[s], solution, fields.membrane, transportFieldSubsets.membrane)
    Interpolate(interInitial[s], solution, fields.inter, transportFieldSubsets.inter)
end
transportDisc:adjust_solution(solution)
solution:set_consistent_storage_type()

UpdateWaterFlux(solution)
for i = 1, 2 do
    print(string.format("Solvent drag water flux nephron %d [mm^3/s]: Apical %.6e, " ..
        "Basolateral %.6e", i, waterFlux.apical[i], waterFlux.basolateral[i]))
end
print(string.format("Membrane areas [mm^2]: Apical %.6e, Basolateral %.6e",
    waterAreaTotal.apical, waterAreaTotal.basolateral))

previousBudget = SoluteBudget(solution)
maxBalanceErrorPercent = 0.0
for _, s in ipairs(soluteOrder) do
    print(string.format("BUDGET t=0 %s: mass=%.10e (mM mm^3)", soluteLabel[s],
        previousBudget[s].mass))
end

------------------------------------------------------------------------------------------
-- Time discretization
------------------------------------------------------------------------------------------

WriteTransportOutput(solution, 0, 0.0)
CheckBounds(solution)

solTimeSeries = SolutionTimeSeries()
solTimeSeries:push(solution:clone(), 0.0)
gridLevel = solution:grid_level()
transportJacobian = AssembledLinearOperator(timeDisc, gridLevel)
transportDefect = ConsistentVector()
transportCorrection = ConsistentVector()
flowCorrection = ConsistentVector()
flowSolver:set_convergence_check(flowStepConv)

print("Assembling transport Jacobian and initializing GMG...")
transportStart = GetClockS()
timeDisc:prepare_step(solTimeSeries, dt)
SetupTransportSolver()
print(string.format("Transport setup time: %.3f s", GetClockS() - transportStart))

positivityFailed = false
solverFailed = false
numSteps = math.floor(endTime / dt + 0.5)
time = 0.0
print("Starting transient transport solve...")
for step = 1, numSteps do
    timeDisc:prepare_step(solTimeSeries, dt)
    timeDisc:prepare_step_elem(solTimeSeries, dt)
    local converged = true
    local log = {}

    -- (1) Flow block (stationary Stokes--Darcy, concentrations held)
    local flowStart = GetClockS()
    flowStepDisc:assemble_defect(flowDefect, solution)
    local flowNorm = VecNorm(flowDefect)
    local flowLog = string.format("flow %.3e", flowNorm)
    if not (flowNorm == flowNorm) then converged = false end
    if converged and flowNorm > flowStepTolerance then
        flowCorrection:set(0.0)
        if not flowSolver:apply_return_defect(flowCorrection, flowDefect) then
            converged = false
            flowLog = flowLog .. " flow-solver-failed"
        end
        VecScaleAdd2(solution, 1.0, solution, -1.0, flowCorrection)
        flowStepDisc:assemble_defect(flowDefect, solution)
        flowLog = flowLog .. string.format(" (lin %d) -> %.3e", flowStepConv:step(),
                                           VecNorm(flowDefect))
        UpdateWaterFlux(solution)
        SetupTransportSolver()
    else
        flowLog = flowLog .. " (held)"
    end
    local flowTime = GetClockS() - flowStart

    -- (2) Transport block (flow held at the new flow)
    local transportStepStart = GetClockS()
    if (previousCorrections or 0) > jacobianRebuildCorrections then
        SetupTransportSolver()
        log[#log + 1] = "[J rebuilt]"
    end
    local corrections = 0
    for correction = 0, transportMaxCorrections do
        timeDisc:assemble_defect(transportDefect, solution, gridLevel)
        local norm = VecNorm(transportDefect)
        log[#log + 1] = string.format("%.3e", norm)
        if not (norm == norm) or norm > 1.0e30 then converged = false; break end
        if norm < transportDefectAbsolute then break end
        if correction == transportMaxCorrections then converged = false; break end
        transportCorrection:set(0.0)
        if not transportLinearSolver:apply_return_defect(transportCorrection, transportDefect) then
            converged = false
            log[#log + 1] = "linear-solver-failed"
        end
        log[#log + 1] = string.format("(lin %d)", transportLinearSolver:step())
        VecScaleAdd2(solution, 1.0, solution, -1.0, transportCorrection)
        corrections = corrections + 1
    end
    previousCorrections = corrections
    time = solTimeSeries:time(0) + dt
    print(string.format("STEP %d t=%.6g | %s, %.2f s | transport defect %s, %.2f s | %s",
        step, time, flowLog, flowTime, table.concat(log, " "),
        GetClockS() - transportStepStart, converged and "converged" or "NOT CONVERGED"))
    if not converged then solverFailed = true; break end

    -- the budget uses the old solution series, so evaluate it before the push
    TransportStepCallback(step, time, dt, solution, solTimeSeries)

    local oldest = solTimeSeries:oldest()
    VecScaleAssign(oldest, 1.0, solution)
    solTimeSeries:push_discard_oldest(oldest, time)
    timeDisc:finish_step_elem(solTimeSeries, gridLevel)
end

if ProcRank() == 0 then reabsorptionFile:close() end
print("Reabsorption time series: " .. reabsorptionFileName)
print(string.format("Transport time: %.3f s; total %.3f s",
    GetClockS() - transportStart, GetClockS() - totalStartTime))
print(string.format("Maximum per-step mass-balance error: %.3e%%", maxBalanceErrorPercent))
print("Positivity: " .. (positivityFailed and "FAILED" or "ok"))
print("Output prefix: " .. outputName)
if solverFailed then print("Transport solver: FAILED") end
if solverFailed or positivityFailed or maxBalanceErrorPercent > massBalanceTolerancePercent then
    print("TWO_NEPHRON_TRANSPORT: COMPLETE WITH FAILED CHECKS")
else
    print("TWO_NEPHRON_TRANSPORT: COMPLETE")
end

------------------------------------------------------------------------------------------
-- End of File
------------------------------------------------------------------------------------------
