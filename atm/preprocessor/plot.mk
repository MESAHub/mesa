include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := atm-plot
SRCS := src/plot.f90
INTERNAL_DEPENDS_ON := const utils
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile
