DIM       = 2
COMP      = gnu
PRECISION = DOUBLE
DEBUG     = FALSE
USE_MPI   = FALSE
USE_OMP   = FALSE
USE_GRAV  = TRUE

CASTRO_HOME ?= ../../..
PROBLEM_DIR ?= ./

EOS_DIR            := tillotson
NETWORK_DIR        := general_null
GENERAL_NET_INPUTS := $(abspath $(PROBLEM_DIR)/materials.net)

Bpack := $(PROBLEM_DIR)/Make.package
Blocs := $(PROBLEM_DIR)

# Honor the floating-point traps enabled in the inputs file.
ifeq ($(COMP),llvm)
  XTRA_CXXFLAGS += -ffp-exception-behavior=strict
endif

include $(CASTRO_HOME)/Exec/Make.Castro
