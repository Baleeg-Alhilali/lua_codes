----------------------------------------------------------
--
--   Transport of an Level-Set Function by the high-res. flux-based level-set method
--
--   Author: D. Logashenko
--
----------------------------------------------------------
PrintBuildConfiguration()



ug_load_script ("ug_util.lua")
ug_load_script ("util/load_balancing_util.lua")

------------------------------------------------------------------------------------------
-- Geometry and time interval
------------------------------------------------------------------------------------------

dim			= 2
gridName	= "Darcy_V3.ugx"

numRefs 	= 6 -- number of refinements of the initial grid
numPreRefs 	= 1 -- this grid level is considered as the most coarse one for the numerics
endTime		=  5  -- [s] = 3 min
--endTime		= 10 * 24 * 60 * 60
dt			= 0.1 -- [s] 


upwind		= "full" -- upwind type for the transport equation: "no", "full" or "partial"

vtk_file_name = "Darcy_2D" -- VTK output file name base

------------------------------------------------------------------------------------------
-- Geological parameters, initial and boundary conditions
------------------------------------------------------------------------------------------

Porosity = 0.1
MolecularDiffusion = 1.0e-9     ---- Na Diffusion coef
Permeability = 1.0e-6           ---- permeability of Na estimation 
Viscosity = 3.3e-3                --- the dynamic viscosity of the fluid

function PressureStart(x, y, t)
	return 9810 * (1-y) 
end


function ConcentrationDirichletBnd(x, y, t)
    if x > 0.1 and x < 0.9 then
        return true, 1.0
    end

    return false, 0.0
end


------------------------------------------------------------------------------------------
-- Initialize ug4; use the block algebra for the pairs (c, p) (2 components per block)
------------------------------------------------------------------------------------------

InitUG(dim, AlgebraType("CPU", 2));

--------------------------------------------------------------------------------
--  Setup Domain and Approximation Space
--------------------------------------------------------------------------------

-- create the domain, load the grid and refine it
dom = util.CreateDomain(gridName, numPreRefs, {"Lumen", "BtmBnd", "TopBnd"})
balancer.RefineAndRebalanceDomain(dom, numRefs - numPreRefs)


-- set up approximation space
approxSpace = ApproximationSpace(dom)
approxSpace:add_fct("c", "Lagrange", 1)
approxSpace:add_fct("p", "Lagrange", 1)
approxSpace:init_levels()
approxSpace:init_top_surface()

print("approximation space:")
approxSpace:print_statistic()

-- Order the DoFs:
OrderLex (approxSpace, "y")

--------------------------------------------------------------------------------
--  Setup the spatial FV Discretization
--------------------------------------------------------------------------------

Gravity = ConstUserVector(0.0)
Gravity:set_entry(1, -9.81)

-- create dirichlet boundary for concentration
dirichletBND = DirichletBoundary()
dirichletBND:add("ConcentrationDirichletBnd", "c", "TopBnd")
dirichletBND:add(0, "c", "BtmBnd")
-- TopCorners
--dirichletBND:add(0, "p", "TopCorners")

-- density
function DensityFct(c) return 1000 + 200 * c end
function DDensityFct_c(c) return 200 end
Density = LuaUserFunctionNumber("DensityFct", 1);
Density:set_deriv(0, "DDensityFct_c");

-- Darcy Velocity (as a linker)
DarcyVelocity = DarcyVelocityLinker(); 
DarcyVelocity:set_permeability(Permeability)
DarcyVelocity:set_viscosity(Viscosity)
DarcyVelocity:set_density(Density)
DarcyVelocity:set_gravity(Gravity)

-- flow equation
FlowEq = ConvectionDiffusionFV1("p", "Lumen")
FlowEq:set_mass_scale(0.0)
FlowEq:set_flux(DarcyVelocity)

-- transport equation
TransportEq = ConvectionDiffusionFV1("c", "Lumen")
TransportEq:set_upwind(UpwindFV1(upwind))
TransportEq:set_mass_scale(Porosity)
TransportEq:set_velocity(DarcyVelocity)
TransportEq:set_diffusion( MolecularDiffusion)

-- associate the density with the unknown of the transport equation (i.e. c)
Density:set_input(0, TransportEq:value())
-- associate the Darcy velocity with the unknown of the flow equation (i.e. p)
DarcyVelocity:set_pressure_gradient(FlowEq:gradient())

-- set up the global discretization
domainDisc = DomainDiscretization(approxSpace)
domainDisc:add(TransportEq)
domainDisc:add(FlowEq)
domainDisc:add(dirichletBND)

--------------------------------------------------------------------------------
--  Set up the solver
--------------------------------------------------------------------------------
-- create algebraic Preconditioner
ilu = ILU()
ilu:set_beta(0.1)
--ilu:set_debug(dbgWriter)



ilutSolver = LinearSolver()
ilutSolver:set_preconditioner(ilu)
ilutSolver:set_convergence_check(ConvCheck(10000, 1e-6, 1e-2, false))

exactSolver = LU()

baseSolver=exactSolver
--baseSolver=ilutSolver


--smoother=vanka
smoother=ilu
--numSmooth=2*numRefs
numPreSmooth=3
numPostSmooth=3
gmg = GeometricMultiGrid(approxSpace)
gmg:set_discretization(domainDisc)
gmg:set_base_level(numPreRefs)
gmg:set_base_solver(baseSolver)
gmg:set_smoother(smoother)
gmg:set_cycle_type("V")
gmg:set_num_presmooth(numPreSmooth)
gmg:set_num_postsmooth(numPostSmooth)
--gmg:set_damp(MinimalResiduumDamping())
gmg:set_damp(0.9)
gmg:set_rap(true)
--gmg:set_ordering("x")
--gmg:set_damp(MinimalEnergyDamping())

--gmg:set_debug(dbgWriter)


BiCGStabSolver = BiCGStab()
BiCGStabSolver:set_preconditioner(gmg)
--BiCGStabSolver:set_preconditioner(vanka)
BiCGStabSolver:set_convergence_check(ConvCheck(100, 1e-6, 1e-2, true))
BiCGStabSolver:set_compute_fresh_defect_when_finished(true)

-- create Linear Solver
convCheck = ConvCheck(1000, 1e-10, 1e-2, true)
convCheck:set_verbose(true)


gmgSolver = LinearSolver()
gmgSolver:set_preconditioner(gmg)
gmgSolver:set_convergence_check(ConvCheck(100, 1e-8, 1e-02, true))
-- create Exact solver


-- choose a solver
solver = exactSolver
solver = baseSolver
solver = BiCGStabSolver
--solver = vankaSolver
--solver = gmgSolver --- este era el bueno
--solver = ilutSolver
--solver = linSolver

newtonConvCheck = ConvCheck()
newtonConvCheck:set_maximum_steps(120)
newtonConvCheck:set_minimum_defect(1e-5)
newtonConvCheck:set_reduction(1e-7)
newtonConvCheck:set_verbose(true)

newtonLineSearch = StandardLineSearch()
newtonLineSearch:set_maximum_steps(5)
newtonLineSearch:set_lambda_start(1)
newtonLineSearch:set_reduce_factor(0.5)
newtonLineSearch:set_accept_best(true)
newtonLineSearch:set_check_all(false)



newtonSolver = NewtonSolver()
newtonSolver:set_linear_solver(solver)
newtonSolver:set_convergence_check(newtonConvCheck)
newtonSolver:set_line_search(newtonLineSearch)
newtonSolver:set_reassemble_J_freq(0)

--newtonSolver:init(op)


--

-----------------------------------------------------------------------------------------
-- Ploter for the results
------------------------------------------------------------------------------------------

out = VTKOutput()
out:clear_selection()
out:select_nodal("c", "c")
out:select_nodal("p", "p")
out:select(DarcyVelocity, "q")

------------------------------------------------------------------------------------------
-- Set up and apply the time stepping scheme
------------------------------------------------------------------------------------------

-- grid function for the solution
u = GridFunction(approxSpace)

-- Set the initial condition
Interpolate("PressureStart", u, "p")
Interpolate(0, u, "c")

-- Set up the time discretization and the time stepping scheme
timeDisc = ThetaTimeStep(domainDisc, 1.0) -- Implicit Euler: 1.0
timeIntegrator = SimpleTimeIntegrator(timeDisc)
timeIntegrator:set_solver(newtonSolver)
timeIntegrator:attach_observer(VTKOutputObserver(vtk_file_name, out))

-- Compute the time steps
timeIntegrator:set_time_step(dt)
timeIntegrator:apply(u, endTime, u, 0.0)

------------------------------------------------------------------------------------------
-- End of File
------------------------------------------------------------------------------------------