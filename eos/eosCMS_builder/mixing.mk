include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := eos-cms-mixing
SRCS := src/cms_mixing.f90
INTERNAL_DEPENDS_ON := const math
INCLUDE_DIRS := src ../private
BINTYPE := executable

include $(MAKE_DIR)/Makefile
