include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := kap-plotter
SRCS := src/kap_plotter.f90
INTERNAL_DEPENDS_ON := const utils math num eos chem kap
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile

$(MODULE_PATH_kap-plotter)/kap_plotter.dat: $(OBJ_OUT)
	cd $(MODULE_PATH_kap-plotter); ../../$(OBJ_OUT)

kap-plot: $(MODULE_PATH_kap-plotter)/kap_plotter.dat
	cd $(MODULE_PATH_kap-plotter); ./plotter.py

.PHONY: kap-plot
