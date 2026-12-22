-- job.lua
--
-- Supersonic flow of air over a thick, cold, steel plate, with heat transfer to the plate.
-- This is a small case for trying out the 'lmr distribute-blocks' command.
-- The blocks are of unequal size, so it matters how they are shared among MPI tasks.
--
-- The flow, material and solver settings come from
-- examples/lmr/2D/cylinder-coupled-fluid-thermal/transient
--
--      +-----------+------+------+----+
--      |     1     |  3   |  5   | 7  |
--      +-----------+------+------+----+   fluid
--      |     0     |  2   |  4   | 6  |
--      +===========+======+======+====+
--      |     8     |  9   |  10  | 11 |   solid
--      +-----------+------+------+----+
--
-- Date: 2026-12-22

config.solver_mode = "transient"
config.dimensions = 2

-- ==========================================================
-- Freestream conditions
-- ==========================================================
nsp, nmodes, gmodel = setGasModel('ideal-air.gas')
gs = GasState:new{gmodel}
T_wall = 294.444   -- K
gs.T = 241.5       -- K
gs.p = 648.11      -- Pa
V_inf = 2034.235   -- m/s
gmodel:updateThermoFromPT(gs)

inflow = FlowState:new{p=gs.p, T=gs.T, velx=V_inf}
initial = inflow

registerSolidModels{
   stainless_steel_321 = ConstantPropertiesModel:new{rho=8030.0, k=16.24, Cp=502.48},
}

-- ==========================================================
-- Grids: four columns, with two fluid rows above one solid row
-- ==========================================================
dx = 1.0e-3  -- cell size, metres
nis = {20, 10, 10, 6}
njLower = 12
njUpper = 7
njSolid = 5

function makeGrid(x0, y0, ni, nj)
   local patch = CoonsPatch:new{
      p00=Vector3:new{x=x0,       y=y0},
      p10=Vector3:new{x=x0+ni*dx, y=y0},
      p11=Vector3:new{x=x0+ni*dx, y=y0+nj*dx},
      p01=Vector3:new{x=x0,       y=y0+nj*dx}
   }
   return StructuredGrid:new{psurface=patch, niv=ni+1, njv=nj+1}
end

-- All of the fluid grids need to be registered before the solid grids.
x0 = 0.0
for i, ni in ipairs(nis) do
   local westTag, eastTag
   if i == 1 then westTag = "inflow" end
   if i == #nis then eastTag = "outflow" end
   registerFluidGrid{
      grid=makeGrid(x0, 0.0, ni, njLower),
      fsTag="initial",
      bcTags={west=westTag, east=eastTag}
   }
   registerFluidGrid{
      grid=makeGrid(x0, njLower*dx, ni, njUpper),
      fsTag="initial",
      bcTags={west=westTag, east=eastTag, north="outflow"}
   }
   x0 = x0 + ni*dx
end

x0 = 0.0
for i, ni in ipairs(nis) do
   local westTag, eastTag
   if i == 1 then westTag = "adiabatic" end
   if i == #nis then eastTag = "adiabatic" end
   registerSolidGrid{
      grid=makeGrid(x0, -njSolid*dx, ni, njSolid),
      ssTag="initial_temperature",
      modelTag="stainless_steel_321",
      bcTags={west=westTag, east=eastTag, south="fixed_temperature"}
   }
   x0 = x0 + ni*dx
end
identifyGridConnections()

-- ==========================================================
-- Blocks
-- ==========================================================
makeFluidBlocks({inflow=InFlowBC_Supersonic:new{flowState=inflow},
                 outflow=OutFlowBC_SimpleExtrapolate:new{}},
                {initial=initial})

makeSolidBlocks({adiabatic=SolidAdiabaticBC:new{},
                 fixed_temperature=SolidFixedTBC:new{T=T_wall}},
                {initial_temperature=T_wall})

-- The distribution of blocks may be set from the environment, for example:
--    LMR_MPI_TASKS=3 LMR_MPI_DIST=round-robin LMR_MPI_PREASSIGN=0:1,7:0 lmr prep-sim
preassign = {}
for blkId, task in string.gmatch(os.getenv("LMR_MPI_PREASSIGN") or "", "(%d+):(%d+)") do
   preassign[tonumber(blkId)] = tonumber(task)
end
mpiDistributeBlocks{ntasks=tonumber(os.getenv("LMR_MPI_TASKS") or 4),
                    dist=os.getenv("LMR_MPI_DIST") or "load-balance",
                    preassign=preassign}

-- ==========================================================
-- Solver settings
-- ==========================================================
config.flux_calculator = "ausmdv"
config.interpolation_order = 2
config.viscous = true
config.spatial_deriv_calc = "least_squares"
config.spatial_deriv_locn = "cells"
config.gasdynamic_update_scheme = "pc"
config.cfl_value = 0.4
config.dt_init = 1.0e-9
config.max_time = 1.0e-3  -- seconds
config.max_step = 10
config.dt_plot = config.max_time
