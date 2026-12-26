include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := neu-plotter
SRCS := src/neu_plotter.f90
INTERNAL_DEPENDS_ON := const utils math neu num
INCLUDE_DIRS :=
BINTYPE := executable

include $(MAKE_DIR)/Makefile

neu-plot: $(BUILD_DIR_neu-plotter)/bin/neu-plotter
	cd $(MODULE_PATH_neu-plotter);../../$<
	cd $(MODULE_PATH_neu-plotter);./plotter.py

.PHONY: neu-plot
