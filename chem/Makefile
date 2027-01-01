include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := chem
SRCS := public/chem_def.f90 \
        public/chem_lib.f90 \
        private/chem_isos_io.f90 \
        private/lodders_mod.f90 \
        private/nuclide_set_mod.f90
SRCS_CHECK := test/src/test_chem.f90
INTERNAL_DEPENDS_ON := const utils math
EXTERNAL_DEPENDS_ON :=
BINTYPE := lib

# Testing

CHECK_RESULTS_GOLDEN := test/test_output

# Install

MODULES := chem_def.mod chem_lib.mod
INSTALL_INCLUDES :=
EXTRACT_DATA_COMMANDS += $(DATA_DIR)/chem_data/.extract-completed

include $(MAKE_DIR)/Makefile

$(DATA_DIR)/chem_data/.extract-completed: $(MODULE_PATH_chem)/data $(wildcard $(MODULE_PATH_chem)/data/*)
	rm -rf $(DATA_DIR)/chem_data
	cp -r $(MODULE_PATH_chem)/data $(DATA_DIR)/chem_data
	touch $@
