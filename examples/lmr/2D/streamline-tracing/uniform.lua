-- uniform.lua
print("Set up a uniform flow, at an angle to a strongly stretched grid.")
-- There is no need to run the flow solver.
-- We trace streamlines through the initial flow field, for which we know the exact answer.
--
config.solver_mode = "transient"
setGasModel('ideal-air.gas')
flow = FlowState:new{p=1.0e5, T=300.0, velx=100.0, vely=20.0}
--
-- The cells grow rapidly with x, so that the last cell covers more than half of the domain.
quad = CoonsPatch:new{p00={x=0,y=0}, p10={x=1,y=0}, p11={x=1,y=1}, p01={x=0,y=1}}
cf = RobertsFunction:new{end0=true, end1=false, beta=1.0005}
registerFluidGrid{
   grid=StructuredGrid:new{psurface=quad, niv=6, njv=21, cfList={north=cf, south=cf}},
   fsTag="flow"
}
makeFluidBlocks({}, {flow=flow})
--
config.max_time = 1.0e-3
config.max_step = 1
