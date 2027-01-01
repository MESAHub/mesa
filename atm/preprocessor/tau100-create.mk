include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := atm-tau100-create
SRCS := src/create_tau100.f90
INTERNAL_DEPENDS_ON := const utils math atm chem eos kap interp_2d
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile
