# makefile for Eilmer
# Builds main simulation program by default.
# For example:
# make install
#
# We need some trickery in make to get a newline into a string. We define it as a variable.
define nl


endef

define pythonpath-dep-msg

--------------------------------------------------------------------------
WARN: The PYTHONPATH installation method will be deprecated in the future.
      	Removing $(INSTALL_DIR)/lib from PYTHONPATH allows for
      	installation to virtual-envs.
--------------------------------------------------------------------------
endef 

DMD_ALLOWED_OPTS := dmd ldc2
# We can specify the DMD64 compiler as DMD=dmd on the command-line
# when invoking this makefile.
DMD ?= ldc2
ifeq ($(filter $(DMD), $(DMD_ALLOWED_OPTS)),)
    $(warning DMD=$(DMD) is not available as an option for setting the D compiler.)
    $(warning Available options are:${nl}    $(DMD_ALLOWED_OPTS))
    $(error Exiting unsuccessfully.${nl}Please fix DMD selection on command line or as environment variable setting.)
endif
NVCC ?= nvcc
GPP ?= g++
# default is NOT to opt out of MPI build
OPT_OUT_MPI ?= 0
MPI_IMPLEMENTATION := OpenMPI
# default is NOT to use MPICH
WITH_MPICH ?= 0

# FLAVOUR options are debug, fast, profile
# Flags for each compiler will be determined on this option.
# As default, we compile with the 'debug' option which produces a code
# that will have better checks and more detailed error messages.
# The 'fast' option requests production mode and to include optimisations.
FLAVOUR_ALLOWED_OPTS := debug fast profile
FLAVOUR ?= debug
ifeq ($(filter $(FLAVOUR), $(FLAVOUR_ALLOWED_OPTS)),)
    $(warning FLAVOUR=$(FLAVOUR) is not available as an option for building.)
    $(warning Available options are: ${nl}    $(FLAVOUR_ALLOWED_OPTS))
    $(error Exiting unsuccessfully.${nl}Please fix FLAVOUR selection.)
endif
WITH_FPE ?= 1

# PLATFORM options are linux, macosx
ifeq ($(shell uname -s), Darwin)
    PLATFORM := macosx
else
    PLATFORM := linux
endif
$(info PLATFORM=$(PLATFORM))

WITH_OPENCL_GPU_CHEM ?= 0
WITH_CUDA_GPU_CHEM ?= 0
DEBUG_CHEM ?= 0
WITH_DIAGNOSTICS ?= 0
MULTI_SPECIES_GAS ?= 1
MULTI_T_GAS ?= 1
MHD ?= 1
NK ?= 1
TURBULENCE ?= 1
SCALAR_SHOCK_FUNCTION ?= 0
WITH_E4DEBUG ?= 0
WITH_CHECK_JAC ?=0

# For the ldc2 compiler, we can turn on some extra checking at run-time.
# There will be a computational cost associated with these checks.
WITH_THREAD_SANITIZER ?= 0
WITH_ADDRESS_SANITIZER ?= 0

OPENMPI_DIR := ../extern/OpenMPI
OPENMPI_FILES := $(OPENMPI_DIR)/source/mpi/package.d

MPI_DIR = $(OPENMPI_DIR)
MPI_FILES = $(OPENMPI_FILES)

MPICH_DIR := ../extern/cray-mpich
MPICH_FILES := $(MPICH_DIR)/mpi.d

PROGRAMS := lmr lmr-debug
SUB_PROGRAMS := lmr-run lmrZ-run
ifeq ($(OPT_OUT_MPI), 0)
	SUB_PROGRAMS += lmr-mpi-run lmrZ-mpi-run
endif
ifeq ($(WITH_MPICH),1)
    MPI_LIBRARY_DIRS = $(shell mpicc -link_info | cut -d' ' -f 3)
    MPI_LIB_DIRS_SEARCH = $(foreach d, $(MPI_LIBRARY_DIRS), -L$d)
    MPI_DIR = $(MPICH_DIR)
    MPI_FILES = $(MPICH_FILES)
	MPI_IMPLEMENTATION := MPICH
endif
ifeq ($(WITH_CHECK_JAC), 1)
	SUB_PROGRAMS += lmr-check-jacobian lmrZ-check-jacobian
endif
SHARE_FILES :=
ETC_FILES := lmr.cfg
PY_PROG_DIR := python-programs
PY_PROGRAMS := lmr-verify
WITH_PY_TOOLS ?= 0
AUX_PROGRAMS := prep-gas ugrid_partition prep-chem chemkin2eilmer prep-kinetics
AUX_PROGRAMS += gdtk-module

MPI_LIBRARY_DIRS = $(shell mpicc --showme:libdirs)
MPI_LIB_DIRS_SEARCH = $(foreach d, $(MPI_LIBRARY_DIRS), -L-L$d)

include lmr-files.mk

UTIL_DIR := ../util
include $(UTIL_DIR)/util_files.mk

NM_DIR := ../nm
include $(NM_DIR)/nm_files.mk

NML_DIR := ../lib
include $(NML_DIR)/nml_files.mk

GAS_DIR := ../gas
GAS_PACKAGE := gas
include $(GAS_DIR)/gas_files.mk

GRID_DIR := ../grid_utils
include $(GRID_DIR)/grid_utils_files.mk

KINETICS_DIR := ../kinetics
include $(KINETICS_DIR)/kinetics_files.mk

GEOM_DIR := ../geom
include $(GEOM_DIR)/geom_files.mk

GASDYN_DIR := ../gasdyn
include $(GASDYN_DIR)/gasdyn_files.mk

EQC_DIR := ../extern/eqc/source
LIBEQC := $(EQC_DIR)/libeqc.a
include $(EQC_DIR)/eqc_files.mk

NTYPES_DIR := ../ntypes
NTYPES_FILES := $(NTYPES_DIR)/complex.d

GZIP_DIR := ../extern/gzip
GZIP_FILES := $(GZIP_DIR)/gzip.d

LUA_DIR := ../../extern/lua-5.4.3
LIBLUA := $(LUA_DIR)/install/lib/liblua.a
LIBLUAPATH := $(LUA_DIR)/install/lib

DYAML_DIR := ../extern/D-YAML/source/dyaml
include $(DYAML_DIR)/dyaml_files.mk

TINYENDIAN_DIR := ../extern/tinyendian/source
include $(TINYENDIAN_DIR)/tinyendian_files.mk

MPL_DIR := ../extern/matplotlib.d/source
MPL_FILES := $(MPL_DIR)/matplotlibd/pyplot.d \
	$(MPL_DIR)/matplotlibd/core/pycall.d \
	$(MPL_DIR)/matplotlibd/core/translate.d

GPERF_DIR := ../extern/gperftools_d/source/gperftools_d
GPERF_FILES := $(GPERF_DIR)/heap_profiler.d \
	$(GPERF_DIR)/malloc_extension_c.d \
	$(GPERF_DIR)/malloc_hook_c.d \
	$(GPERF_DIR)/profiler.d \
	$(GPERF_DIR)/stacktrace.d \
	$(GPERF_DIR)/tcmalloc.d \

# The install destination.
INSTALL_DIR ?= $(HOME)/gdtkinst

# The build destination sits locally for present
BUILD_DIR := ../../build
BUILD_DATE := $(shell date)

REVISION_STRING := $(shell git rev-parse --short HEAD)
FULL_REVISION_STRING := $(shell git rev-parse HEAD)
REVISION_AGE := $(shell git log -1 --format=%cd --date=relative)
REVISION_DATE := $(shell git log -1 --format=%cd)
REPO_DIR := $(shell cd ../../; pwd)

DFLAGS :=
DLINKFLAGS :=

ifeq ($(DMD), dmd)
    DEBUG_DFLAGS := -w -g -debug -version=flavour_debug
    PROFILE_DFLAGS := -profile -w -g -O -release -boundscheck=off -version=flavour_profile
    FAST_DFLAGS := -w -g -O -release -boundscheck=off -version=flavour_fast
    OF := -of
    DVERSION := -version=
    ifeq ($(findstring with_libplot,$(LIBPLOT_VERSION_STR)), with_libplot)
        DFLAGS := $(DFLAGS) $(DVERSION)$(LIBPLOT_VERSION_STR)
        DLINKFLAGS := $(DLINKFLAGS) -L-lplot
    endif
	DLINKFLAGS := $(DLINKFLAGS) -L-ldl
	ifeq ($(PLATFORM), linux)
		# For note on "-Wl,-E", see: https://web.tecgraf.puc-rio.br/~lhf/ftp/lua/install.html#adding
		# DLINKFLAGS += -L-Wl,-E
		# 2025-04-05 Linker does not recognise this flag on Linux Mint 22 when using the dmd compiler.
	endif
    ifeq ($(PLATFORM), macosx)
        DLINKFLAGS += -L-ld_classic
    endif
endif
ifeq ($(DMD), ldc2)
    # -fprofile-generate will result in profraw files being written
    # that may be viewed, showing the top 10 functions with internal block counts
    # llvm-profdata show -text -topn=10 <profraw-file>
    DEBUG_DFLAGS := -w -g --d-debug --d-version=flavour_debug
    PROFILE_DFLAGS := -fprofile-generate -g -w -O2 -release -enable-inlining -boundscheck=off --d-version=flavour_profile
    ifeq ($(PLATFORM), macosx)
        # 2025-01-15: -O2 messes with the piston-in-tube example on MacOS so we back off to -O1
        FAST_DFLAGS := -w -g -O1 -release -enable-inlining -boundscheck=off --d-version=flavour_fast
    else
        # The usual FAST flags for linux.
        FAST_DFLAGS := -w -g -O2 -release -enable-inlining -boundscheck=off --d-version=flavour_fast
    endif
    ifeq ($(PLATFORM), linux)
	# Full link-time optimization does not play nicely on macOS
	FAST_DFLAGS += -flto=full
    endif
    ifeq ($(WITH_THREAD_SANITIZER), 1)
        DFLAGS := $(DFLAGS) -fsanitize=thread
    endif
    ifeq ($(WITH_ADDRESS_SANITIZER), 1)
        DFLAGS := $(DFLAGS) -fsanitize=address
    endif
    OF := -of=
    DVERSION := -d-version=
    DLINKFLAGS :=
    ifeq ($(WITH_THREAD_SANITIZER), 1)
        DLINKFLAGS := $(DLINKFLAGS) -fsanitize=thread
    endif
    ifeq ($(WITH_ADDRESS_SANITIZER), 1)
        DLINKFLAGS := $(DLINKFLAGS) -fsanitize=address
    endif
    #ifeq ($(FLAVOUR), profile)
    #    DLINKFLAGS := $(DLINKFLAGS) -Wl,-fprofile-generate
    #endif
    ifeq ($(findstring with_libplot,$(LIBPLOT_VERSION_STR)), with_libplot)
        DFLAGS := $(DFLAGS) $(DVERSION)$(LIBPLOT_VERSION_STR)
        DLINKFLAGS := $(DLINKFLAGS) -L-lplot
    endif
	DLINKFLAGS := $(DLINKFLAGS) -L-ldl
	ifeq ($(PLATFORM), linux)
		# For note on "-Wl,-E", see: https://web.tecgraf.puc-rio.br/~lhf/ftp/lua/install.html#adding
		DLINKFLAGS += -L-Wl,-E
	endif
    ifeq ($(PLATFORM), macosx)
		DLINKFLAGS += -L-ld_classic
    endif
endif

# Set the flavour to be compiler correct flags
ifeq ($(FLAVOUR), debug)
    FLAVOUR_FLAGS := $(DEBUG_DFLAGS)
endif
ifeq ($(FLAVOUR), profile)
    FLAVOUR_FLAGS := $(PROFILE_DFLAGS)
endif
ifeq ($(FLAVOUR), fast)
    FLAVOUR_FLAGS := $(FAST_DFLAGS)
    WITH_FPE ?= 0
endif

# Add platform version if necessary
ifeq ($(PLATFORM), macosx)
	DFLAGS += $(DVERSION)macosx
endif

# DIP1008 allows throwing of exceptions in @nogc code. Appeared in 2.079.0, 2018-03-01.
# This rules out the use of gdc for compiling the code.
DFLAGS += -dip1008
DFLAGS += -I..

ifeq ($(DEBUG_CHEM),1)
    DFLAGS += $(DVERSION)debug_chem
endif

ifeq ($(WITH_FPE),1)
    DFLAGS += $(DVERSION)enable_fp_exceptions
endif

ifeq ($(MULTI_SPECIES_GAS),1)
    DFLAGS += $(DVERSION)multi_species_gas
endif

ifeq ($(MULTI_T_GAS),1)
    DFLAGS += $(DVERSION)multi_T_gas
endif

ifeq ($(MHD),1)
    DFLAGS += $(DVERSION)MHD
endif

ifeq ($(NK),1)
    DFLAGS += $(DVERSION)newton_krylov
endif

ifeq ($(TURBULENCE),1)
    DFLAGS += $(DVERSION)turbulence
endif

ifeq ($(SCALAR_SHOCK_FUNCTION),1)
    DFLAGS += $(DVERSION)shock_fn_for_turb
endif

default: $(PROGRAMS) $(SUB_PROGRAMS)

# Optional requirements for installation
ifeq ($(WITH_PY_TOOLS),1)
install: $(PY_PROGRAMS)
endif

# The pipe symbol (|) separates normal prerequisites from order-only ones.
# Order-only prerequisites being updated do *not* cause the target to
# become out of date. This prevents unneccesary rebuilds of targets when
# only the build-time changes in `buildinfo.json`.
#
# Including `buildinfo.json` as a order-only prerequisite here ensures that
# all programs have the same build information (i.e. build-time) when
# calling `make install`.
install: $(PROGRAMS) $(SUB_PROGRAMS) $(AUX_PROGRAMS) | buildinfo.json
	- mkdir -p $(INSTALL_DIR)/bin
	- mkdir -p $(INSTALL_DIR)/lib
	- mkdir -p $(INSTALL_DIR)/etc
	- mkdir -p $(INSTALL_DIR)/share
	cp $(PROGRAMS) $(INSTALL_DIR)/bin
	cp $(SUB_PROGRAMS) $(INSTALL_DIR)/bin
	cp lua-modules/*.lua $(INSTALL_DIR)/lib/
	cp lmr.cfg $(INSTALL_DIR)/etc/
	cp $(LUA_DIR)/install/bin/* $(BUILD_DIR)/bin
	cp $(LUA_DIR)/install/lib/lpeg.so $(BUILD_DIR)/lib
	cp -r ../lib/* $(BUILD_DIR)/lib
	cp $(NML_LUA_MODULES) $(BUILD_DIR)/lib
	cp gdtk-module $(INSTALL_DIR)/share
	cp share/* $(INSTALL_DIR)/share
	cp -r $(BUILD_DIR)/* $(INSTALL_DIR)

clean:
	- rm *.o
	- rm -rf $(BUILD_DIR)/*
	- rm $(PROGRAMS)
	- rm $(SUB_PROGRAMS)
	- rm -rf $(PY_PROG_DIR)/__pycache__ $(PY_PROG_DIR)/*.egg-info $(PY_PROG_DIR)/build
	- rm lmrconfig_with_str_subst.d
	- rm runsim_shared.d runsim_mpi.d
	- rm -f gdtk-module
	- rm -f lmr-check-jacobian lmrZ-check-jacobian
	- cd $(OPENMPI_DIR); make clean
	- cd $(MPICH_DIR); make clean
	- cd $(LUA_DIR); make clean
	- cd $(GEOM_DIR); make clean
	- cd $(GZIP_DIR); make clean
	- cd $(GAS_DIR); make clean; rm -f libgas.a
	- cd $(KINETICS_DIR); make clean
	- cd $(GRID_DIR); make clean
	- cd $(EQC_DIR); make clean

$(LIBGASF):
	cd $(GAS_DIR); make BUILD_DIR=$(BUILD_DIR) DMD=$(DMD) libgasf.a

$(LIBLUA):
	cd $(LUA_DIR); make $(PLATFORM) local PLATFORM=$(PLATFORM)

$(LIBEQC):
	cd $(EQC_DIR); make

$(MPI_FILES):
	cd $(MPI_DIR); make

# Makefiles don't like multiline strings. Using define and nl is
# the cleanest way to make a multiline variable.
define buildinfo
{
    "buildDate": "$(BUILD_DATE)",
    "revisionDate": "$(REVISION_DATE)",
    "revisionId": "$(REVISION_STRING)",
    "fullRevisionId": "$(FULL_REVISION_STRING)",
    "parallelType": "$(MPI_IMPLEMENTATION)"
}
endef

buildinfo.json:
	@echo "Creating 'buildinfo.json'..."
	# Ensure the define becomes a proper multi-line string.
	@printf '%b' '$(subst ${nl},\n,${buildinfo})' > $@

LMR_SRC_DEPS := \
	$(DYAML_FILES) \
	$(EQC_SRC_FILES) \
	$(GASDYN_FILES) \
	$(GAS_FILES) \
	$(GEOM_FILES) \
	$(GRID_FILES) \
	$(GZIP_FILES) \
	$(KINETICS_FILES) \
	$(LIBEQC) \
	$(LMR_BC_FILES) \
	$(LMR_CMD_FILES) \
	$(LMR_CORE_FILES) \
	$(LMR_EFIELD_FILES) \
	$(LMR_SOLID_FILES) \
	$(NM_FILES) \
	$(NTYPES_FILES) \
	$(TINYENDIAN_FILES) \
	$(UTIL_FILES)
	
LMR_LUA_DEPS := \
	$(GASDYN_LUA_FILES) \
	$(GAS_LUA_FILES) \
	$(KINETICS_LUA_FILES) \
	$(LIBLUA) \
	$(LMR_LUA_FILES) \
	$(NM_LUA_FILES)

# A user-defined-function to reduce the duplication of the d-lang compiler
# recipe. The output will be the caller recipe name and source files will
# be all dependencies of the caller recipe.
# All variables are inherited from the caller recipe.
define build_lmr_entry
$(DMD) $(FLAVOUR_FLAGS) $(DFLAGS) $(OF)$@ $^ $(DLINKFLAGS) -J=.
endef

# The pattern of `target ...: variable-assignment` is termed
# "target specific variable assignment". These variable assignments are
# local to the context of the invoked target recipe.
lmr-debug: FLAVOUR_FLAGS = $(DEBUG_DFLAGS)
lmr-debug lmr: main.d $(LMR_SRC_DEPS) $(LMR_LUA_DEPS) | buildinfo.json 
	$(call build_lmr_entry)

# Use the pattern rule % to match *all* lmrZ[...] targets.
# Add complex specialisations to all complex versions of programs
lmrZ%: DFLAGS += $(DVERSION)complex_numbers

# Add MPI specialisations
lmr-mpi-run lmrZ-mpi-run: DFLAGS += $(DVERSION)mpi_parallel
lmr-mpi-run lmrZ-mpi-run: DLINKFLAGS += -L-lmpi $(MPI_LIB_DIRS_SEARCH)
lmr-mpi-run lmrZ-mpi-run: $(MPI_FILES)

# Enable runsim main() function for lmr-runners
lmr%run: DFLAGS += $(DVERSION)run_main
lmr%run: $(LMR_SRC_DEPS) $(LMR_LUA_DEPS) | buildinfo.json
	$(call build_lmr_entry)

lmr%check-jacobian: $(LMR_CMD)/checkjacobian.d $(LMR_SRC_DEPS) $(LMR_LUA_DEPS) | buildinfo.json
	$(call build_lmr_entry)

# INSTALL_DIR/.venv - Create our own if none already exist
# Allow the user to specify their own virtual environment.
# This can be done with `make VENV=$VIRTUAL_ENV install` if the
# environment is already active.
VENV ?= $(INSTALL_DIR)/.venv
PYTHON ?= python3

ifeq ($(wildcard $(VENV)),)
# The venv directory doesn't exist at all; we shall create it w/ pip
$(VENV)/bin/pip:
	$(info Creating virtual environment ...)
	$(PYTHON) -m venv $(VENV) --prompt gdtk
else
# The venv directory exists, but we don't manage it.
# It's a user error if they haven't installed pip to this venv.
$(VENV)/bin/pip:
	$(error $(VENV) exists but has no pip. Install pip to $(VENV) or delete $(VENV) to continue)
endif

# For backwards compatibility during the transition, a user should be able to
# use PYTHONPATH on a new system. A user would call `make USE_PYTHONPATH=1 install`
USE_PYTHONPATH ?= $(shell echo ":$$PYTHONPATH:" | grep -c ":$(INSTALL_DIR)/lib:")

ifeq ($(USE_PYTHONPATH), 0)
# Here, we use virtual environments

# Any individual target will just use the "bundle" target
python-tools $(PY_PROGRAMS) &: | $(VENV)/bin/pip
	$(info Installing python tool/s)
	$(VENV)/bin/pip install ./$(PY_PROG_DIR)
	- install -d $(INSTALL_DIR)/bin
	- ln -sf $(addprefix $(INSTALL_DIR)/.venv/bin/,$(PY_PROGRAMS)) $(INSTALL_DIR)/bin/.

else  # USE_PYTHONPATH == 1
# This is just a fallback while we migrate to virtual-environments

$(PY_PROGRAMS):
	$(info Installing python tool/s)
	$(warning $(pythonpath-dep-msg))
	- install -d $(INSTALL_DIR)/bin
	- install -m 755 $(PY_PROG_DIR)/lmr_verify.py $(INSTALL_DIR)/bin/lmr-verify

endif  # if USE_PYTHONPATH

#### Auxiliary programs but part of making an eilmer install useful
prep-gas:
	cd $(GAS_DIR); make BUILD_DIR=$(BUILD_DIR) DMD=$(DMD) PLATFORM=$(PLATFORM) build-prep-gas

ugrid_partition:
	- mkdir -p $(BUILD_DIR)/bin
	cd $(GRID_DIR); make BUILD_DIR=$(BUILD_DIR) DMD=$(DMD) PLATFORM=$(PLATFORM) ugrid_partition
	cd $(GRID_DIR); cp ugrid_partition $(BUILD_DIR)/bin

prep-chem chemkin2eilmer prep-kinetics:
	cd $(KINETICS_DIR); make BUILD_DIR=$(BUILD_DIR) PLATFORM=$(PLATFORM) build-$@

gdtk-module:
	sed -e 's+PUT_REVISION_STRING_HERE+$(REVISION_STRING)+' \
		-e 's+PUT_COMPILER_NAME_HERE+$(DMD)+' \
		-e 's+PUT_INSTALL_DIR_HERE+$(INSTALL_DIR)+' \
		-e 's+PUT_REPO_DIR_HERE+$(REPO_DIR)+' \
		-e 's+PUT_BUILD_DATE_HERE+$(BUILD_DATE)+' \
		-e 's+PUT_REVISION_AGE_HERE+$(REVISION_AGE)+' \
		-e 's+PUT_REPO_DIR_HERE+$(REPO_DIR)+' \
		./gdtk-module-template > gdtk-module

# Special Targets
# ===============
# The .INTERMEDIATE target will ensure that generated files are removed after
# a successful recipe *if* the files did not exist prior to calling the recipe.
.INTERMEDIATE: buildinfo.json
# The .PHONY target will ensure that recipes are *always* run, regardless of
# if their dependencies (if any) are out of date.
.PHONY: install clean
