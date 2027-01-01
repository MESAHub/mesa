include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := atm-ck-read
SRCS := src/ckread.f90
INTERNAL_DEPENDS_ON := const
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile
