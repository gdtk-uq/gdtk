LMR_DIR := lmrsim
NTASKS ?= 3

help:
	@echo "Main targets available are:"
	@echo "   prep"
	@echo "   sweep"
	@echo "   balance [NTASKS=3]"
	@echo "   mpirun [NTASKS=3]"
	@echo "   post"

prep: prep-gas grid init

prep-gas: ideal-air.lua
	lmr prep-gas -i ideal-air.lua -o ideal-air.gas

grid:
	lmr prep-grid

init:
	lmr prep-sim

# Report on the load balance for a range of task counts.
sweep:
	lmr load-balance --sweep=1,8
	cat load-balance-report.txt

# Change the number of MPI tasks, without repeating the prep stage.
balance:
	lmr load-balance --ntasks=$(NTASKS)

mpirun:
	mpirun -np $(NTASKS) lmr-mpi-run

post: vtk

vtk:
	lmr snapshot2vtk --all

test:
	PYTHONDONTWRITEBYTECODE=1 pytest -v

clean:
	- rm -rf $(LMR_DIR)
	- rm -f ideal-air.gas load-balance-report.txt
