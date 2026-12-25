include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := stella-extras
SRCS := stella_extras.f90
INTERNAL_DEPENDS_ON := const utils math colors interp_1d interp_2d
INCLUDE_DIRS :=
BINTYPE := executable

include $(MAKE_DIR)/Makefile

stella-extras-run: $(OBJ_OUT)
	cd $(MODULE_PATH_stella-extras); $(abspath $<)

.PHONY: stella-extras-run
