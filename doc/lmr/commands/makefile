COMMANDS := prep-gas \
	prep-reactions \
	prep-energy-exchange \
	prep-grid \
	prep-sim \
	distribute-blocks \
	run \
	snapshot2vtk \
	probe-flow \
	slice-flow \
	extract-line \
	extract-streamline \
	compute-norms
	

all: $(COMMANDS)

clean:
	- rm *.txt

$(COMMANDS):
	lmr help $@ > $@.txt

