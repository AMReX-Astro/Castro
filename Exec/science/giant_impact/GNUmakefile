DIM       = 3
COMP      = gnu
PRECISION = DOUBLE
DEBUG     = FALSE
USE_MPI   = FALSE
USE_OMP   = FALSE
USE_GRAV  = TRUE

CASTRO_HOME ?= ../../..
PROBLEM_DIR ?= ./

EOS_DIR            := rocky
NETWORK_DIR        := general_null
NETWORK_INPUTS     := rocky.net

Bpack := $(PROBLEM_DIR)/Make.package
Blocs := $(PROBLEM_DIR)

# Honor the floating-point traps enabled in the inputs file.
ifeq ($(COMP),gnu)
  XTRA_CXXFLAGS += -ftrapping-math
endif
ifeq ($(COMP),llvm)
  XTRA_CXXFLAGS += -ffp-exception-behavior=strict
endif

include $(CASTRO_HOME)/Exec/Make.Castro
