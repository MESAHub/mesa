include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := eos
SRCS := public/eos_def.f90 \
        public/eos_lib.f90 \
        private/create_EXCOR7_table.f90 \
        private/create_FSCRliq8_table.f90 \
        private/eos_blend.f90 \
        private/eoscms_eval.f90 \
        private/eos_ctrls_io.f90 \
        private/eosde_eval.f90 \
        private/eosdt_eval.f90 \
        private/eosdt_load_tables.f90 \
        private/eosdt_support.f90 \
        private/eos_helm_eval.f90 \
        private/eos_initialize.f90 \
        private/eospc_eval.f90 \
        private/eospt_eval.f90 \
        private/gauss_fermi.f90 \
        private/helm_alloc.f90 \
        private/helm.f90 \
        private/helm_polynomials.f90 \
        private/ideal.f90 \
        private/ion_offset.f90 \
        private/pc_eos.f90 \
        private/pc_support.f90 \
        private/skye_coulomb.f90 \
        private/skye_coulomb_liquid.f90 \
        private/skye_coulomb_solid.f90 \
        private/skye.f90 \
        private/skye_ideal.f90 \
        private/skye_thermodynamics.f90 \
        other/other_eos.f90
SRCS_CHECK = test/src/test_eos.f90 \
             test/src/eos_support.f90 \
             test/src/test_eos_blend.f90 \
             test/src/test_eos_support.f90
INTERNAL_DEPENDS_ON := const math utils chem num auto_diff interp_1d interp_2d
EXTERNAL_DEPENDS_ON :=
BINTYPE := lib
INCLUDE_DIRS := private public defaults

# Testing

CHECK_RESULTS_GOLDEN := test/test_output

# Install

MODULES := eos_def.mod eos_lib.mod
INSTALL_INCLUDES := public/helm_def.dek
EXTRACT_DATA_COMMANDS += $(DATA_DIR)/eosFreeEOS_data/.extract-completed $(DATA_DIR)/eosCMS_data/.extract-completed $(DATA_DIR)/eosDT_data/.extract-completed $(DATA_DIR)/eosPC_support_data/.extract-completed

include $(MAKE_DIR)/Makefile

$(DATA_DIR)/eosFreeEOS_data/.extract-completed: $(MODULE_PATH_eos)/eosFreeEOS_data.tar.xz
	rm -rf $(DATA_DIR)/eosFreeEOS_data/
	rm -rf $(DATA_DIR)/eosDT_data/cache/
	tar -xJf $(MODULE_PATH_eos)/eosFreeEOS_data.tar.xz -C $(DATA_DIR)
	touch $@

$(DATA_DIR)/eosCMS_data/.extract-completed: $(MODULE_PATH_eos)/eosCMS_data.tar.xz
	rm -rf $(DATA_DIR)/eosCMS_data/
	tar -xJf $(MODULE_PATH_eos)/eosCMS_data.tar.xz -C $(DATA_DIR)
	touch $@

$(DATA_DIR)/eosDT_data/.extract-completed: $(MODULE_PATH_eos)/eosDT_data.tar.xz $(MODULE_PATH_eos)/helm_table.dat.xz
	rm -rf $(DATA_DIR)/eosDT_data/
	tar -xJf $(MODULE_PATH_eos)/eosDT_data.tar.xz -C $(DATA_DIR)
	xz --decompress --keep --stdout $(MODULE_PATH_eos)/helm_table.dat.xz > $(DATA_DIR)/eosDT_data/helm_table.dat
	touch $@

$(DATA_DIR)/eosPC_support_data/.extract-completed:
	rm -rf $(DATA_DIR)/eosPC_support_data
	mkdir -p $(DATA_DIR)/eosPC_support_data
	mkdir -p $(DATA_DIR)/eosPC_support_data/cache
	touch $@
