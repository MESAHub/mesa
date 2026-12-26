include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := kap
SRCS = \
   private/cubic_interpolator.f90 \
   private/op_def.f90 \
   private/op_load.f \
   private/op_load_master.f90 \
   private/op_common.f \
   private/op_ev.f90 \
   private/op_osc.f \
   private/op_radacc.f90 \
   private/op_eval.f90 \
   private/op_eval_mombarg.f90 \
   private/kap_eval_support.f90 \
   private/condint.f90 \
   private/load_co_kap.f90 \
   private/load_kap.f90 \
   private/kap_eval_fixed.f90 \
   private/kap_eval_co.f90 \
   private/kap_eval.f90 \
   private/kap_ctrls_io.f90 \
   private/kapcn.f90 \
   private/kap_aesopus.f90 \
   public/kap_def.f90 \
   public/kap_lib.f90 \
   other/other_elect_cond_opacity.f90 \
   other/other_compton_opacity.f90 \
   other/other_radiative_opacity.f90
SRCS_CHECK = \
   test/src/test_kap.f90 \
   test/src/test_kap_support.f90
INTERNAL_DEPENDS_ON := const utils math auto_diff num chem interp_1d interp_2d forum eos
EXTERNAL_DEPENDS_ON :=
BINTYPE := lib
INCLUDE_DIRS := private public defaults

# Testing

CHECK_RESULTS_GOLDEN := test/test_output

# Install

MODULES := kap_def.mod kap_lib.mod
EXTRACT_DATA_COMMANDS += $(DATA_DIR)/kap_data/.extract-completed

include $(MAKE_DIR)/Makefile

$(DATA_DIR)/kap_data/.extract-completed: $(MODULE_PATH_kap)/kap_data.tar.xz $(MODULE_PATH_kap)/kapcn_data.txz $(MODULE_PATH_kap)/AESOPUS_AGSS09.h5
	rm -rf $(DATA_DIR)/kap_data
	mkdir -p $(DATA_DIR)/kap_data
	tar -xJf $(MODULE_PATH_kap)/kap_data.tar.xz -C $(DATA_DIR)
	tar -xJf $(MODULE_PATH_kap)/kapcn_data.txz -C $(DATA_DIR)
	cp $(MODULE_PATH_kap)/AESOPUS_AGSS09.h5 $(DATA_DIR)/kap_data
	touch $@
