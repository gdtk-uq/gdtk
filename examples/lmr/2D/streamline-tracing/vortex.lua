-- vortex.lua
print("Set up a flow in solid-body rotation about the origin.")
-- There is no need to run the flow solver.
-- We trace streamlines through the initial flow field, for which we know the exact answer.
--
config.solver_mode = "transient"
setGasModel('ideal-air.gas')
function vortex(x, y, z)
   return FlowState:new{p=1.0e5, T=300.0, velx=-100.0*y, vely=100.0*x}
end
--
-- Use several blocks so that the streamlines cross block boundaries.
quad = CoonsPatch:new{p00={x=-1,y=-1}, p10={x=1,y=-1}, p11={x=1,y=1}, p01={x=-1,y=1}}
registerFluidGridArray{
   grid=StructuredGrid:new{psurface=quad, niv=41, njv=41},
   nib=2, njb=2,
   fsTag="flow"
}
makeFluidBlocks({}, {flow=vortex})
--
config.max_time = 1.0e-3
config.max_step = 1
