------------------------------------------------------------------------------------------
-- Navier-Stokes equation, 3d
-- Discretization: Vertex-centered, stabilized
------------------------------------------------------------------------------------------

-- Load utility scripts (e.g. from from ugcore/scripts)
ug_load_script ("ug_util.lua")
ug_load_script ("util/load_balancing_util.lua")

------------------------------------------------------------------------------------------
-- Get command line parameters
------------------------------------------------------------------------------------------

-- Physical parameters
dim 		= util.GetParamNumber("-dim", 2, "dimensionality of the problem")
geometry	= util.GetParam ("-geom", "Dune2D_quads")
mu_a 	= util.GetParamNumber("-visc_a", 1.48e-05, "kinematic viscosity")
mu_s 	= util.GetParamNumber("-visc_s", 1.48e+0, "kinematic viscosity")
rho_a 	= util.GetParamNumber("-rho_a", 1.2, "Air Density")
rho_s 	= util.GetParamNumber("-rho_s", 10, "Sand Density")
diameter 	= util.GetParamNumber("-diameter", 1e-03, "Particle Diameter")
inflow		= util.GetParamNumber("-inflow", 3, "max. inflow velocity")
c_max		= util.GetParamNumber("-max concentration value", 0.635, "max volume fraction")
viscosity_model		= util.GetParamNumber("-granular_model", 2, "Options:  0 Constant, 1 Einstein model, 2 Rheology(I) modified pressure, 3 Rheology(I) hydrostatic pressure")


CFL_max= util.GetParamNumber("-cfl", 0.3, "max  CFL number")


walls		= util.GetParam ("-walls", "Bottom")




undefined    = -3458789.116


-- Numerical parameters
numRefs 	= util.GetParamNumber("-numRefs", 5, "number of grid refinements")
numPreRefs 	= util.GetParamNumber("-numPreRefs", 0, "number of prerefinements (parallel)")
bConvRates  = util.HasParamOption("-convRate", "compute convergence rates")
bBenchmarkRates = util.HasParamOption("-benchRate", "compute benchmark rates")

turbViscMethod = util.GetParam("-turbulenceModel","no")
modellconstant = util.GetParamNumber("-c",0.1)

bStokes 	= util.HasParamOption("-Stokes","If defined, only Stokes Eq. computed")
bNoLaplace 	= util.HasParamOption("-noLaplace", "If defined, only laplace term used")
bExactJac 	= util.HasParamOption("-exactJac", "If defined, exact jacobian used")
bPecletBlend= util.HasParamOption("-PecletBlend", "If defined, Peclet Blend used")
upwind      = util.GetParam("-upwind", "lps", "Upwind type full or lps")
bPac        = util.HasParamOption("-pac", "If defined, pac upwind used")
stab        = util.GetParam("-stab", "flow", "Stabilization type (fields or flow)")
diffLength  = util.GetParam("-difflength", "cor", "Diffusion length type")



dt = util.GetParamNumber("-dtScale", 0.0005)
timeMethod = util.GetParam("-timeMethod","euler")
numTimeSteps =  util.GetParamNumber("-numTimeSteps", 1000)
bSave          = util.HasParamOption("-save","If defined solution vector is safed after every step")
outputFactor     = util.GetParam("-output", 100, "output every ... steps")
tsOffset       = util.GetParamNumber("-tsOffset",0) 
startTime = util.GetParamNumber("-starttime",undefined) 
-- Grid file name
gridName = geometry .. ".ugx"

-- Subsets used in the problem
allSubsets = "Inner,Left, Right,Top, Bottom"
--allSubsets = "Inner," .. walls .. ",Inlet,Outlet,TopWall"

print (" Geometry: " .. geometry .. " (file " .. gridName .. "), dim = " .. dim)
print (" Physical parameter:")
print ("	visc		= " .. mu_a)
print ("	inflow		= " .. inflow)
print ("	Stokes		= " .. tostring (bStokes))
print ("	walls		= " .. walls)
print (" Numerical parameter:")
print ("	numRefs		= " .. numRefs)
print ("	numPreRefs	= " .. numPreRefs)
print ("	noLaplace	= " .. tostring (bNoLaplace))
print ("	exactJac	= " .. tostring (bExactJac))
print ("	PecletBlend = " .. tostring (bPecletBlend))
print ("	upwind		= " .. upwind)
print ("	pac			= " .. tostring (bPac))
print ("	stab		= " .. stab)
print ("	difflength	= " .. diffLength)

------------------------------------------------------------------------------------------
-- Initialize UG4, load, refine and distribute the grid
------------------------------------------------------------------------------------------

InitUG (dim, AlgebraType("CPU", dim +2))

if dim == 3 then
	fct_cmp_tbl = {"u", "v", "w", "p"}
	vel_cmp_tbl = {"u", "v", "w"}
else
	fct_cmp_tbl = {"u", "v", "p"}
	vel_cmp_tbl = {"u", "v"}
end	

-- Create the domain, load the grid and refine it
dom = util.CreateDomain (gridName, numPreRefs)
balancer.RefineAndRebalanceDomain (dom, numRefs - numPreRefs)

print ("Domain-info:")
print (dom:domain_info():to_string())

-- Create the vertex-centered approximation space
approxSpace = ApproximationSpace (dom)

approxSpace:add_fct("u", "Lagrange",1,allSubsets)
approxSpace:add_fct("v", "Lagrange",1,allSubsets)
--approxSpace:add_fct("w", "Lagrange",1,allSubsets)
approxSpace:add_fct("p", "Lagrange",1,allSubsets)
approxSpace:add_fct("c", "Lagrange",1,allSubsets)


approxSpace:init_levels()
approxSpace:init_top_surface()
approxSpace:print_statistic()

util.solver.defaults.approxSpace = approxSpace


-- Order the DoFs:
OrderLex (approxSpace,  "x")

-- grid function for the solution
u = GridFunction(approxSpace)

------------------------------------------------------------------------------------------
-- Compose the discretization
------------------------------------------------------------------------------------------

H_0=1
h_0=0.1
sigma=0.5
mu_c=5

---------------------------------------------------------------------- Initial DuneShape
function Dune(x,y) 
	if math.abs(x-mu_c)<2 then
		return H_0*   math.exp(     -0.5*math.pow((x-mu_c)/sigma,2) ) -h_0
	else
		return -1
	end
end
---------------------------------------------------------------------- Initial Velocity
function StartValueX(x,y,t) 
	d=1.2*math.pow(1/2,numRefs-1) 
	if y>Dune(x,y,t)+d and y>d
 then
		return inflow
	else
		return 0.0
	end
end
function StartValueY(x,y,t) 
	return 0
end
function StartValueZ(x,y,t) 
	return 0
end
---------------------------------------------------------------------- Initial Pressure
function StartValueP(x,y,t) 
	if y>Dune(x,y) then
		return 0.0
	else 
	return 0*9.81*rho_s*c_max*(Dune(x,y)-y)
	end
end

---------------------------------------------------------------------- Initial VolumeFraction 
dx=0.3*math.pow(1/2,numRefs-1)

function VolumeFraction(x,y,t)
	--if y<0.4*math.pow(1/2,numRefs-1)
 --then return BoundaryVolumeFraction(x,y,t)
	--else
		if y>Dune(x,y) then
			if y>Dune(x,y)+0.2 then
				return 0.0
			else
				return 0.0
			end
		else
			return c_max
		end
	--end
end
function InitialValue_FractionVolume(x,y,t)
	value=( VolumeFraction(x+dx,y,t) + VolumeFraction(x-dx,y,t) +VolumeFraction(x,y+dx,t)+VolumeFraction(x,y-dx,t))/4
	return value
end
---------------------------------------------------------------------- Boundary Condition VolumeFraction 
----------------------------------------------------------- Bottom

function BoundaryVolumeFraction(x,y,t)
	if y>Dune(x,y,t) then
		return 0.0
	else
		return c_max
	end
end

function BottomFlux(x,y,t) return 0 end
----------------------------------------------------------- Outlet
function NeuBND(c) return inflow*c end
function DNeuBND(c) return inflow end
Flux = LuaUserFunctionNumber("NeuBND", 1);
Flux:set_deriv(0, "DNeuBND")


---------------------------------------------------------------------- Inflow
function inflowVel3d(x, y, t)
	if y>Dune(x,y)  then
		return inflow, 0.0
	else
		return 0.0, 0.0
	end
	
end
---------------------------------------------------------------------- Density
function Den_test(c)
	s=math.min(c_max, math.max(c,0))

	return rho_s*s+rho_a*(1-s)
end
function DDen_test(c) 
	return  rho_s-rho_a
end
--Density = LuaUserFunctionNumber("Den_test", 1)
--Density:set_deriv(0, "DDen_test")
Density = GranularDensityLinker(); 
Density:set_fluid_density(rho_a)
Density:set_particle_density(rho_s)
--Density:set_volume_fraction_max(c_max)

---------------------------------------------------------------------- Viscosity
function Visc_test(c) 
	s=math.min(c_max, math.max(c,0))
	return (s*mu_s+(1-s)*mu_a) 
end
function DVisc_test(c) return mu_s-mu_a end
--Visc = LuaUserFunctionNumber("Visc_test", 1)
--Visc:set_deriv(0, "DVisc_test")


Visc = GranularViscosityLinker(); 
Visc:set_viscosity_fluid(mu_a)
Visc:set_friction_coefficient_1(0.3818)
Visc:set_friction_coefficient_2(0.6434)
Visc:set_particle_density(rho_s)
Visc:set_granular_model(viscosity_model)


Ps = ParticlePressureLinker(); 
Ps:set_viscosity_fluid(mu_a)
Ps:set_friction_coefficient_1(0.3818)
Ps:set_friction_coefficient_2(0.6434)
Ps:set_particle_density(rho_s)
Ps:set_granular_model(viscosity_model)

---------------------------------------------------------------------- Gravity
function gravity(c)
	if c<0.1 then
		s=math.min(c_max, math.max(c,0))
		Rho=rho_s*s+rho_a*(1-s)
		return 0,-9.8*(Rho-rho_a)
	else
		return 0,0
	end
end
function Dgravity(c)
	return 0,0
end
Gravity = LuaUserFunctionVectorNumber("gravity",1)
Gravity:set_deriv(0, "Dgravity")

--Gravity = ConstUserVector(0.0)
--Gravity:set_entry(1, -9.81)
---------------------------------------------------------------------- Mass Derivative

Mass_derivative = MassDerivativeLinker(); 
Mass_derivative:set_fluid_density(rho_a)
Mass_derivative:set_particle_density(rho_s)
---------------------------------------------------------------------- Sediment Velocity

DX=0.6*math.pow(1/2,numRefs-1)
Vs=SedimentVelocityLinker()
Vs:set_particle_density(rho_s)
Vs:set_fluid_density(rho_a)
Vs:set_particle_diameter(diameter)
Vs:set_gravity(9.81)
Vs:set_grad_limit(0.3/DX)
Vs:set_vol_limit(0.2)
---------------------------------------------------------------------- Surface Force source

Fs=SurfaceForceLinker()
Fs:set_density(Density)
Fs:set_gravity(-9.81)



-- inner space
NavierStokesDisc = NavierStokesFV1(fct_cmp_tbl, {"Inner"})
NavierStokesDisc:set_exact_jacobian (bExactJac)
NavierStokesDisc:set_stokes (bStokes)
NavierStokesDisc:set_laplace ( bNoLaplace)

NavierStokesDisc:set_upwind (upwind)
NavierStokesDisc:set_peclet_blend (bPecletBlend)
NavierStokesDisc:set_stabilization (stab, diffLength)
NavierStokesDisc:set_pac_upwind (bPac)



if turbViscMethod=="no" then
	--NavierStokesDisc:set_kinematic_viscosity(Visc)
	--NavierStokesDisc:set_kinematic_viscosity(Mu_granular)
else
	if turbViscMethod=="dyn" then
		viscosityData = FV1DynamicTurbViscData(approxSpace,u)
	end
	if turbViscMethod=="sma" then
		viscosityData = FV1SmagorinskyTurbViscData(approxSpace,u,modellconstant)
	end	
	viscosityData:set_turbulence_zero_bnd("Inlet")
	viscosityData:set_kinematic_viscosity(Mu_granular)
	NavierStokesDisc:set_kinematic_viscosity(viscosityData)
end


InletDisc = NavierStokesInflow (NavierStokesDisc)
InletDisc:add ("inflowVel3d", "Left,Right,Top")

-- boundary condition at the outlet
--OutletDisc = NavierStokesNoNormalStressOutflow (NavierStokesDisc)
--OutletDisc:add ("Outlet")



-- boundary condition at the impermeable walls
WallDisc = NavierStokesWall (NavierStokesDisc)
WallDisc:add (walls)

velocity = GridFunctionVectorData(u, "u,v");


TransportEq = ConvectionDiffusion("c", "Inner", "fv1")
TransportEq:set_velocity(velocity)
TransportEq:set_flux(Vs)
TransportEq:set_diffusion(0)
--TransportEq:set_upwind(HRIC())
TransportEq:set_upwind(UpwindFV1("full")) --upwind type for the transport equation: "no", "full" or "partial"
TransportEq:set_upwind_new( ConvectionDiffusionFullUpwind()) 

-- create dirichlet boundary for concentration
--dirichletBND = DirichletBoundary()
--dirichletBND:add("BoundaryVolumeFraction", "c", "Bottom")

BottomNeumannBND = NeumannBoundaryFV1("c")
BottomNeumannBND:add( "BottomFlux","Bottom","Inner")	

OutletNeumannBND = NeumannBoundaryFV1("c")
OutletNeumannBND:add( Flux,"Right","Inner")

print("Transport Equation created.")


---------------------------------------------------------------------------------------
-- Viscosity, Density and Gravitation Input
---------------------------------------------------------------------------------------


--Visc:set_input(0, TransportEq:value())

Visc:set_volume_fraction(TransportEq:value())
Visc:set_pressure(TransportEq:value())
Visc:set_velocity_gradient(NavierStokesDisc:velocity_grad())

Ps:set_volume_fraction(TransportEq:value())
Ps:set_pressure(TransportEq:value())
Ps:set_velocity_gradient(NavierStokesDisc:velocity_grad())

Density:set_volume_fraction(TransportEq:value())
--Density:set_input(0, TransportEq:value())

Gravity:set_input(0, TransportEq:value())

Vs:set_velocity(NavierStokesDisc:velocity())
Vs:set_volume_fraction(TransportEq:value())
Vs:set_volume_grad(TransportEq:gradient())

--Mass_derivative:set_velocity(NavierStokesDisc:velocity())
--Mass_derivative:set_volume_fraction_grad(TransportEq:gradient())


Flux:set_input(0,TransportEq:value())
---------------------------------------------------------------------------------------
-- Set properties input
---------------------------------------------------------------------------------------

--NavierStokesDisc:set_source(gravitation)
NavierStokesDisc:set_density(Density)
NavierStokesDisc:set_kinematic_viscosity(Visc)
--NavierStokesDisc:set_mass_change(Mass_derivative)
--NavierStokesDisc:set_source_surface(Ps)

domainDisc = DomainDiscretization(approxSpace)
domainDisc:add(NavierStokesDisc)
domainDisc:add(WallDisc)
domainDisc:add(InletDisc)

domainDisc:add(TransportEq)
--domainDisc:add(dirichletBND)
domainDisc:add(OutletNeumannBND)
domainDisc:add(BottomNeumannBND)
-- create operator from discretization





-- create the assembled operator for the solver

-- create time discretization
if timeMethod=="cn" then
	timeDisc = ThetaTimeStep(domainDisc)
	timeDisc:set_theta(0.5) -- Crank-Nicolson method
end
if timeMethod=="euler" then
	timeDisc = ThetaTimeStep(domainDisc)
	timeDisc:set_theta(1) -- implicit Euler
end	
if timeMethod=="fracstep" then
	timeDisc = ThetaTimeStep(domainDisc,"FracStep")
end
if timeMethod=="alex" then
	timeDisc = ThetaTimeStep(domainDisc, "Alexander")
end

op = AssembledOperator(timeDisc)

op:init()

if tsOffset==0 then
	Interpolate("StartValueX", u, "u")
	Interpolate("StartValueY", u, "v")

	Interpolate("StartValueP", u, "p")
	Interpolate("InitialValue_FractionVolume", u, "c")
	--LoadVector(u,"currentSolution.vec")
	--print("Reading   ############################")
else
	LoadVector(u,"currentSolution.vec")

end

------------------------------------------------------------------------------------------
-- Set up the solver
------------------------------------------------------------------------------------------

-- For debugging only (to write the intermediate data): --
--util.debug_dir = "FLOW_DEBUG"
--util.debug = { vtk = true, conn_viewer = true }
--util.CreateGridFuncDebugWriter (approxSpace)
-- --

solverDesc =
{
	type = "newton",
--	debug = true, -- for the debug output from the Newton's method
	linSolver =
	{
		type = "bicgstab",
		precond =
		{
			type = "gmg",
			rap = false,
			smoother =
			{
				type = "ilu",
				beta = -0.1
			},
			preSmooth = 3,
			postSmooth = 3,
			baseSolver = "lu",
			baseLevel = numPreRefs,
			ordering = "x"
		},
		convCheck =
		{
			type		= "standard",
			iterations	= 250,
			absolute	= 1e-9,
			reduction	= 1e-2,
			verbose		= true
		}
	},
	lineSearch =
	{
		type			= "standard",
		maxSteps		=3,
		lambdaStart		= 1.0,
		lambdaReduce	= 0.5,
		acceptBest 		= true,
		checkAll		= false
	},
	convCheck =
	{
		type		= "standard",
		iterations	= 200,
		absolute	= 5e-05,
		reduction	= 1e-8,
		verbose		= true
	}
}


solver = util.solver.CreateSolver(solverDesc)

solver:init(op)

if turbViscMethod~="no" then
	solver:add_step_update(viscosityData)
end

if solver:prepare(u) == false then
	print ("Newton solver prepare failed.") exit()
end

-- if solver:apply(u) == false then
--	 print ("Newton solver apply failed.") exit()
-- end


------------------------------------------------------------------------------------------
-- Apply the solver
------------------------------------------------------------------------------------------
-- start
step = 0
if startTime==undefined then
	time = tsOffset * dt
else
	time = startTime
end

if tsOffset==0 then
	-- compute initial vorticity
	--vorticity(vort,u)

	-- write start solution
	print("Writing start values")
	out = VTKOutput()
	out:clear_selection()
	out:select_all(false)
	out:select_nodal ("u,v", "velocity")
	out:select_nodal ("u", "u")
	out:select_nodal ("v", "v")
	out:select_nodal ("p", "p")
	out:select_nodal ("c", "c")
	out:print_subsets("DuneFlow2D", u,"Inner,"..walls..",Left,Right,Top",0,0)
	--out:print("DuneT", u,0,0)
end


-- create new grid function for old value
uOld = u:clone()

tBefore = os.clock()

-- store grid function in vector of  old solutions
solTimeSeries = SolutionTimeSeries()
solTimeSeries:push(uOld, time)

s=cflNumber(u,dt)
for step = 1 + tsOffset, numTimeSteps do
	print("++++++ TIMESTEP " .. step .. " BEGIN ++++++")
	

	-- choose time step

	do_dt = dt


	print("      +++ Time Step  = " .. do_dt .. "  +++++++++++++++++++++++++++++++++++++")
	for stage = 1, timeDisc:num_stages() do
	
		if timeDisc:num_stages() > 1 then
			timeDisc:set_stage(stage)
			print("      +++ STAGE " .. stage .. " BEGIN ++++++")
		end
	
		-- setup time Disc for old solutions and timestep
		timeDisc:prepare_step(solTimeSeries, do_dt)
	
		-- prepare newton solver
		if solver:prepare(u) == false then 
			print ("Newton solver failed at step "..step..".") exit() 
		end 
	
		-- apply newton solver
		if solver:apply(u) == false then 
			print ("Newton solver failed at step "..step..".") exit() 
		end 
		
		-- update new time
		time = solTimeSeries:time(0) + do_dt
	
		-- get oldest solution
		oldestSol = solTimeSeries:oldest()

		-- copy values into oldest solution (we reuse the memory here)
		VecScaleAssign(oldestSol, 1.0, u)
	
		-- push oldest solutions with new values to front, oldest sol pointer is poped from end
		solTimeSeries:push_discard_oldest(oldestSol, time)
	
	end
	
	
	-- compute CFL number
	 
	CFL=cflNumber(u,do_dt)
	print("my CFL is " , CFL)
	dt=math.min(math.max(1.5*CFL,-1),CFL_max)*dt/CFL
		
	-- compute kinetic energy
	ke=kineticEnergy(u)
	--writeNumbers("kineticEnergy.m",step+1,time,ke)
	
	if step % outputFactor == 0 then
	
		-- compute vorticity
		--vort:set(0)
		--vorticity(vort,u)
	
		if (step==numTimeSteps) then
			--SaveVectorForConnectionViewer(u,"currentSolution.vec")
			--print("Saving   ############################")
		end
	
		out = VTKOutput()
		out:clear_selection()
		out:select_all(false)
		out:select_nodal("u,v", "velocity")
		out:select_nodal("u", "u")
		out:select_nodal("v", "v")
		out:select_nodal("p", "p")
		out:select_nodal("c", "c")
		out:print_subsets("DuneFlow2D", u,"Inner,"..walls..",Left,Right,Top",step,time)
		--out:print("DuneT", u,step,time)
		print(" ")
		print("++++++ TIMESTEP " .. step .. "  END ++++++")
		
	end
end

tAfter = os.clock()
print("Computation took " .. tAfter-tBefore .. " seconds.")

print("done.")
