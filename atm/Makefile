include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := atm
SRCS := public/atm_def.f90 \
        public/atm_lib.f90 \
        private/atm_t_tau_uniform.f90 \
        private/atm_t_tau_varying.f90 \
        private/atm_t_tau_relations.f90 \
        private/atm_irradiated.f90 \
        private/atm_table.f90 \
        private/atm_utils.f90 \
        private/table_atm.f90
SRCS_CHECK = test/src/test_atm.f90 test/src/test_atm_setup.f90 test/src/test_atm_support.f90
INTERNAL_DEPENDS_ON := const math utils chem num auto_diff interp_1d interp_2d eos kap
EXTERNAL_DEPENDS_ON :=
BINTYPE := lib

# Testing

CHECK_RESULTS_GOLDEN := test/test_output

# Install

MODULES := atm_def.mod atm_lib.mod
INSTALL_INCLUDES :=
EXTRACT_DATA_COMMANDS += $(DATA_DIR)/atm_data/.extract-completed

include $(MAKE_DIR)/Makefile

$(DATA_DIR)/atm_data/.extract-completed: $(MODULE_PATH_atm)/atm_data $(wildcard $(MODULE_PATH_atm)/atm_data/*)
	rm -rf $(DATA_DIR)/atm_data
	cp -r $(MODULE_PATH_atm)/atm_data $(DATA_DIR)/atm_data
	touch $@
