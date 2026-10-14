include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := eos-plotter
SRCS := src/eos_plotter.f90
INTERNAL_DEPENDS_ON := const utils math chem num eos
INCLUDE_DIRS :=
BINTYPE := executable

include $(MAKE_DIR)/Makefile

eos-plot: $(OBJ_OUT)
	cd $(MODULE_PATH_eos-plotter);../../$(OBJ_OUT)
	cd $(MODULE_PATH_eos-plotter);./regions.py
	cd $(MODULE_PATH_eos-plotter);./plotter.py

.PHONY: eos
