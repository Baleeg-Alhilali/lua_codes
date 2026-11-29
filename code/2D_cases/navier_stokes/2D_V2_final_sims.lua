----------------------------------------------------------
--
--   Transport of an Level-Set Function by the high-res. flux-based level-set method
--
--   Author: D. Logashenko
--
----------------------------------------------------------

ug_load_script ("ug_util.lua")


-- Geometry
dim = 2
gridName = "V1_test2.ugx"
numPreRefs = util.GetParamNumber ("-numPreRefs", 1)
numRefs = util.GetParamNumber ("-numRefs", 3)
dt = util.GetParamNumber ("-dt", 3.1)
OutflowSubsets = "Top,Left,Bottom,Right"



print ("	numRefs				= " .. numRefs)
print ("	numPreRefs			= " .. numPreRefs)
print ("	grid				= " .. gridName)
print ("	dt					= " .. dt)



------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------    ------------------------------------------------------------------------------------------------
-- Loading Domain and Domain Refinement
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
-- 3. Init UG : Initialize ug4; use the block algebra for the pairs (c, p) (2 components per block)
InitUG (dim, AlgebraType ("CPU", 1))
print("InitUG created ----------------------------------- \n\n ")



-- 2. Load a Domain -----------------------------------------------------------------
dom = util.CreateAndDistributeDomain (gridName, numRefs, numPreRefs,  {"Lumen","Membrane", "Inlet","Outlet", "BndBottom","Capsule","BndTop","OutletCaps"})

-- 3. Approximation Space: set up approximation space ---------------------------------
approxSpace = ApproximationSpace (dom)
approxSpace:add_fct ("mol", "Lagrange", 1) -- element 1 
approxSpace:init_levels ()
approxSpace:init_surfaces()
approxSpace:print_statistic ()
print("approximation space created:----------------------------------- \n\n ")


------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
-- PARTIAL DIFFERENTIAL EQUATIONS 
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
-- the diffusion convection in the
vel_max = 50
inlet_top = 5.0
inlet_bottom = 0.0
Init_conctr = 0.145
period = 1 
R = 5
--[[
function inflowVel2d (x, y, t)
	return inflow * (inflow_y_1 - y) * (y - inflow_y_0) / (inflow_R * inflow_R), 0.0
	--return 0.1, 0.0
end
--]]
function Velocity_vec (x, y, t)
	return vel_max*(inlet_top-y)*(y-inlet_bottom)/(vel_max*vel_max), 0.0
	--return 1.0, 0.0
end
function Velocity_vec_outlet (x, y, t)
	return (0.05)*(vel_max / 2) * (1 + math.sin(2 * (22/7) * t / period)+((22/7)/2))*(inlet_top-y)*(y-inlet_bottom)/(vel_max*vel_max), 0.0
	--return 0.1, 0.0
end

function Velocity_vec_Membrane (x, y, t)
	--return 0.0,(1/100000)*(100-x)*(100-x)
	return 0.0, 3.7e-5
end
--[[
function Inflow(x,y,t)
    return 2*math.sin((22/7)*t),0.0
end
]]

function Inflow(x,y,t)
    inflow_V = vel_max * (1-(y^2/R^2))
    inflow_V_t = inflow_V  * ((inflow_V-15.0)/2) * (1+math.sin(2*(22/7) * t))
    return inflow_V_t,0.0

end 

function Outflow(x,y,t)
    return (vel_max-15.0 / 2) * (1 + math.sin(2 * (22/7) * t / period)+((22/7)/2)),0.0
end 

Vel = LuaUserFunctionVectorNumber("Velocity_vec",1)
--vel_max *(inlet_top-y)*(y-inlet_bottom)/(vel_max*vel_max)
DiffusionEq_Lumen = ConvectionDiffusionFV1("mol", "Lumen")  -- DIFUSION PROCESS AND CONVECTION IN THE LUMEN
DiffusionEq_Lumen:set_diffusion(1.33) -- SET DEF COE for Na in blood
DiffusionEq_Lumen:set_velocity(Velocity_vec) -- SET THE VELOCITY VECTOR

-- the diffusion through the Membrane with pressure grediant
DiffusionEq_Membrane = ConvectionDiffusionFV1("mol", "Membrane")  -- DIFUSION PROCESS AND CONVECTION IN THE LUMEN
DiffusionEq_Membrane:set_diffusion(0.01) -- SET DEF COE Na through the membrane 
DiffusionEq_Membrane:set_velocity(Velocity_vec_Membrane) -- SET THE VELOCITY VECTOR In 3.7e-9 using Darcy law when the pressure diffrence is 10 mmHg(m / s)

-- the diffusion through the Capsule
DiffusionEq_Capsule = ConvectionDiffusionFV1("mol", "Capsule")  -- DIFUSION PROCESS AND CONVECTION IN THE LUMEN
DiffusionEq_Capsule:set_diffusion(1.5) -- SET DEF COE Na in ultra-filtrate


-- BOUNDRY CONDITION FOR ALL THE BOUDRIES 
-- NEUMAN IS WHER WE SPECIFY THE GREDIENT
-- negative values means there is an inflow
-- zero means there is an outflow 
-- DIRICH IS WHERE WE SET THE VALUE AT THE BOUNDRY TO A COSTANT NUMBER






dirichletBND = DirichletBoundary()
--dirichletBND:add(0.0, "mol", "BndTop")
--dirichletBND:add(1.0, "mol", "BndBottom")
dirichletBND:add(Init_conctr, "mol", "Inlet")


NeumannBND = NeumannBoundary("mol")
--NeumannBND:add(Inflow, "Inlet","Lumen")                 -- the inflow is a sign function 
--NeumannBND:add(Velocity_vec, "Inlet","Lumen")       -- The inlet speed of the blood from the afferent in (L / min)
NeumannBND:add(Velocity_vec_outlet,"Outlet","Lumen")       -- for V1 geomatery the outlet is (0.53/2) of the inlet( 25.5% of the speed in the x direction)
NeumannBND:add(0.01,"OutletCaps","Capsule")
NeumannBND:add(0.0,"BndTop","Capsule")






print ("Modelo created ----------------------------------- \n\n")

domainDisc = DomainDiscretization(approxSpace) -- Free surface: Using the simple extrapolation for the embedded interface
print ("domainDisc created ----------------------------------- \n\n")
--domainDisc:add(dirichletBND)
domainDisc:add(DiffusionEq_Lumen)
domainDisc:add(DiffusionEq_Capsule)
domainDisc:add(DiffusionEq_Membrane)
domainDisc:add(NeumannBND)
domainDisc:add(dirichletBND)
--domainDisc:add(NeumannBND)


------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
-- SOLUTION
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------

util.solver.defaults.approxSpace = approxSpace  --- yes
print("util.solver.defaults.approxSpace created ----------------------------------- \n\n")

-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
--  Solver
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
--[[solver = LU()
newtonConvCheck = ConvCheck()
newtonConvCheck:set_maximum_steps(10000)
newtonConvCheck:set_minimum_defect(1e-9)
newtonConvCheck:set_reduction(1e-10)
newtonConvCheck:set_verbose(true)
print("newtonConvCheck created ----------------------------------- \n\n")
newtonSolver = NewtonSolver()
newtonSolver:set_linear_solver(solver)
newtonSolver:set_convergence_check(newtonConvCheck)
print("NewtonSolver created ----------------------------------- \n\n")
--]]

solverDesc = { --- yes
    type = "newton", -- nombre del metodo de discretization 
    
    lineSearch = {
        type			= "standard",-- ["standard", "none"]
        maxSteps		= 8,		-- maximum number of line search steps
        lambdaStart		= 1,		-- start value for scaling parameter
        lambdaReduce	= 0.5,		-- reduction factor for scaling parameter
        acceptBest 		= true,		-- check for best solution if true
        checkAll		= false		-- check all maxSteps steps if true 
    },
    
    convCheck = {
        type			= "standard",
        iterations 		= 30,		-- maximum number of iterations
        absolute		= 5e-7,		-- absolut value of defect to be reached; usually 1e-7 - 1e-9
        reduction		= 1e-10,	-- reduction factor of defect to be reached; usually 1e-6 - 1e-8
        verbose			= true		-- print convergence rates if true
    },

    linSolver = 
    {
        type = "bicgstab", -- "bicgstab"¸¸, "cg", "gmres", "lu"
        precond = {
            type		= "gmg",	-- preconditioner ["gmg", "ilu", "ilut", "jac", "gs", "sgs"]
            smoother	= "ilu",	-- pre- and postsmoother, only for gmg ["ilu", "ilut", "jac", "gs", "sgs"]
            cycle		= "V",		-- gmg-cycle ["V", "F", "W"]
            preSmooth	= 2,		-- number presmoothing steps
            postSmooth	= 2,		-- number postsmoothing steps
            rap			= false,	-- comutes RAP-product instead of assembling if true
            baseLevel	= numPreRefs,-- gmg - coarsest level
            baseSolver	= "lu",
        },

        convCheck = {
            type		= "standard",
            iterations	= 100,		-- number of iterations
            absolute	= 1e-8,		-- absolut value of defact to be reached; usually 1e-8 - 1e-10 (may not be larger than in newton section)
            reduction	= 1e-5,		-- reduction factor of defect to be reached
            verbose		= true,		-- print convergence rates if true
        }
    }
} 
print("solverDesc created ----------------------------------- \n\n")


newtonSolver = util.solver.CreateSolver(solverDesc) --- yes
print(newtonSolver:config_string())
print("Solver Setup created ----------------------------------- \n\n")





-- Grid function for the solution of the solution (mol)  - 
u = GridFunction(approxSpace) --- no necesito crear una matri<  --- yes
u:set(0.0) -- set initial value to 0
print("GridFunction created ----------------------------------- \n\n")
	



Interpolate(0, u, "mol", "BndTop")
Interpolate(0, u, "mol", "Capsule")
Interpolate(Init_conctr, u, "mol", "Lumen")
Interpolate(0, u, "mol", "BndBottom")
print("Initial condition created ----------------------------------- \n\n")



--  VTK-objects: ---> ULTIMA SECCION : OUTPUT: - Ploter for the results--------------------------
out = VTKOutput() -- yes 
out:clear_selection() -- yes
print("VTKOutput created ----------------------------------- \n\n")
-- variables que vas a poder visualiar en paraview
out:select_nodal("mol", "mol") -- concentracion 
out:set_write_subset_indices(true)
print("select_nodal created ----------------------------------- \n\n")
vtk_file_name = "Result_V1" -- VTK output file name base



numTimeSteps = 600
endTime = dt * numTimeSteps
time = 0
step = 0

--------------------------------
--  Setup Time Discretization --
--------------------------------

timeDisc = util.CreateTimeDisc(domainDisc, "ImplEuler", 1)
timeDisc:set_stage(1)

--------------------
--  Algebra setup --
--------------------
newtonSolver:init(AssembledOperator(timeDisc))



-------------------
-- Time stepping --
-------------------
-- create new grid function for old value
uold = u:clone() -- create a copy of the solution
solTimeSeries = SolutionTimeSeries()
solTimeSeries:push(uold, time)




for step = 1, numTimeSteps do

	print("++++++ TIMESTEP " .. step .. " BEGIN ++++++")
	timeDisc:prepare_step(solTimeSeries, dt)
	newtonSolver:prepare(u)
	newtonSolver:apply(u)
	print("Solver applied ----------")


	-- update new time
	time = timeDisc:future_time()

	out:print(vtk_file_name, u, step, time)

	-- update time series
	local oldestSol = solTimeSeries:oldest() -- obtain  the reference the oldest solution
	VecAssign(oldestSol,u) -- ssign the neew to the oldes - reinitialize the oldest solution with the new values

	solTimeSeries:push_discard_oldest(oldestSol, time) -- push the oldest solition swith the new values  to the front, oldest sol pointer is poped  fromn end
	print("++++++ TIMESTEP " .. step .. " END ++++++++")




end



out:write_time_pvd(vtk_file_name, u)
print("The output is saved in ".. vtk_file_name)



