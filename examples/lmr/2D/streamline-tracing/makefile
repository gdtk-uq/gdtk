LMR_DIR := lmrsim

help:
	@echo "Main targets available are:"
	@echo "   prep-uniform"
	@echo "   post-uniform"
	@echo "   prep-vortex"
	@echo "   post-vortex"

gas: ideal-air.lua
	lmr prep-gas -i ideal-air.lua -o ideal-air.gas

prep-uniform: gas uniform.lua
	lmr prep-grid --job=uniform.lua
	lmr prep-sim --job=uniform.lua

post-uniform:
	lmr extract-streamline --start-points="0.05,0.5" --output=streamline-uniform.data

prep-vortex: gas vortex.lua
	lmr prep-grid --job=vortex.lua
	lmr prep-sim --job=vortex.lua

post-vortex:
	lmr extract-streamline --start-points="0.5,0.01" --max-cells=200 --output=streamline-vortex.data

test:
	PYTHONDONTWRITEBYTECODE=1 pytest -v

clean:
	- rm -rf $(LMR_DIR)
	- rm -f ideal-air.gas streamline-uniform.data streamline-vortex.data
