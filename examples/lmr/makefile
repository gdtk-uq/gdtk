# Look for pytest under different names
PYTEST := $(shell which pytest)
PYTEST := $(or $(PYTEST), pytest-3)

test:
	PYTHONDONTWRITEBYTECODE=1 $(PYTEST) -v

quick-test:
	PYTHONDONTWRITEBYTECODE=1 $(PYTEST) -v -m short

# Spread the tests over NWORKERS (needs pytest-xdist), one file per worker,
# then run the MPI tests one at a time.
NWORKERS ?= 4

parallel-test:
	PYTHONDONTWRITEBYTECODE=1 $(PYTEST) -v -n $(NWORKERS) --dist loadfile -m "not mpi"
	PYTHONDONTWRITEBYTECODE=1 $(PYTEST) -v -m mpi

examples-listing.adoc: elc.adoc
	asciidoctor-reducer $< | awk -f insert-imagesdir.awk > $@

examples-listing.html: examples-listing.adoc
	asciidoctor $<

clean:
	- rm examples-listing.adoc
	- rm examples-listing.html

