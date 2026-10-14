include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := eos-cms-resample
SRCS := src/cms_resample.f90
INTERNAL_DEPENDS_ON := const math interp_1d
INCLUDE_DIRS := src ../private
BINTYPE := executable

include $(MAKE_DIR)/Makefile
