include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := kap-preprocessor
SRCS := src/co_enhanced.f90 \
	src/create_tables.f90 \
	src/ferg_logP.f90 \
	src/ferguson.f90 \
	src/fixed_metal.f90 \
	src/freedman.f90 \
	src/kap_support.f90 \
	src/opal_type1.f \
	src/opal_type2.f
INTERNAL_DEPENDS_ON := const utils math chem eos interp_1d interp_2d kap
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile

$(BUILD_DIR_kap-preprocessor)/kap_input_data/.extract-completed: $(MODULE_PATH_kap-preprocessor)/kap_input_data.tar.xz
	tar -xf $< -C $(BUILD_DIR_MODULE)
	touch $@

$(BUILD_DIR_kap-preprocessor)/ags09/.extract-completed: $(MODULE_PATH_kap-preprocessor)/AESOPUS/aesopus_ags09.tar.xz
	mkdir -p $(dir $@)
	tar -xf $< -C $(dir $@)
	touch $@

KAP_LOGT_POINTS := $(BUILD_DIR_kap-preprocessor)/logT_points_Fe $(BUILD_DIR_kap-preprocessor)/logT_points_highT_8.0 $(BUILD_DIR_kap-preprocessor)/logT_points_highT_8.7 $(BUILD_DIR_kap-preprocessor)/logT_points_lowT_2.7 $(BUILD_DIR_kap-preprocessor)/logT_points_lowT_3.0 $(BUILD_DIR_kap-preprocessor)/logT_points_lowT_Freedman11

$(KAP_LOGT_POINTS):
	cp $(MODULE_PATH_kap-preprocessor)/$(notdir $@) $@

define kap
@echo kap-preprocessor $1 $2 $3
@cd $(BUILD_DIR_MODULE); bin/kap-preprocessor $(MODULE_PATH_kap-preprocessor)/$1 $2 $3
endef

define kap-fixed-metal
$(call kap,$1,0.0000,-1)
$(call kap,$1,0.0001,-1)
$(call kap,$1,0.0003,-1)
$(call kap,$1,0.0010,-1)
$(call kap,$1,0.0020,-1)
$(call kap,$1,0.0040,-1)
$(call kap,$1,0.0100,-1)
$(call kap,$1,0.0200,-1)
$(call kap,$1,0.0300,-1)
$(call kap,$1,0.0400,-1)
$(call kap,$1,0.0600,-1)
$(call kap,$1,0.0800,-1)
$(call kap,$1,0.1000,-1)
endef

define kap-co-enhanced
$(call kap,$1,0.000,-1)
$(call kap,$1,0.001,-1)
$(call kap,$1,0.004,-1)
$(call kap,$1,0.010,-1)
$(call kap,$1,0.020,-1)
$(call kap,$1,0.030,-1)
$(call kap,$1,0.050,-1)
$(call kap,$1,0.100,-1)
endef

define kap-freedman
$(call kap,$1,0.007452,0)
$(call kap,$1,0.014760,0)
$(call kap,$1,0.029024,0)
$(call kap,$1,0.069840,0)
$(call kap,$1,0.130292,0)
$(call kap,$1,0.321456,0)
$(call kap,$1,0.428844,0)
endef

define kap-oplib
python $(MODULE_PATH_kap-preprocessor)/spline_OPLIB_tables.py $(BUILD_DIR_kap-preprocessor)/kap_input_data/oplib/$1/ $(BUILD_DIR_kap-preprocessor)/data/kap_data/
endef

$(BUILD_DIR_kap-preprocessor)/.data-build-completed: $(BUILD_DIR_kap-preprocessor)/kap_input_data/.extract-completed $(KAP_LOGT_POINTS) $(OBJ_OUT) | $(BUILD_DIR_kap-preprocessor)/data/kap_data/.
	# As of r8118 file is empty kap_input_data/opal/A05+Ne
	# do_one inlist_a05+Ne
# This is broken (SIGFPE due to negative opacity), 1.0 is way outside the table
# boundaries (also doesn't seem to be in use)
#	$(call kap,inlist_Fe,1.0,0.0)

	$(call kap-fixed-metal,inlist_a09)
	$(call kap-co-enhanced,inlist_a09_CO)

	$(call kap-fixed-metal,inlist_OP_a09_nans_removed_by_hand)
	$(call kap-fixed-metal,inlist_OP_gs98)

	$(call kap-freedman,inlist_lowT_Freedman11)

	$(call kap-fixed-metal,inlist_lowT_fa05_gs98)
	$(call kap-fixed-metal,inlist_lowT_fa05_gs98_aFe_m2)
	$(call kap-fixed-metal,inlist_lowT_fa05_gs98_aFe_p2)
	$(call kap-fixed-metal,inlist_lowT_fa05_gs98_aFe_p4)
	$(call kap-fixed-metal,inlist_lowT_fa05_gs98_aFe_p6)
	$(call kap-fixed-metal,inlist_lowT_fa05_gs98_aFe_p8)

	$(call kap-fixed-metal,inlist_lowT_fa05_gn93)
	$(call kap-fixed-metal,inlist_lowT_fa05_ags04)
	$(call kap-fixed-metal,inlist_lowT_fa05_a09)

	$(call kap-fixed-metal,inlist_lowT_af94_gn93)

	$(call kap-fixed-metal,inlist_gn93)
	$(call kap-co-enhanced,inlist_gn93_CO)

	$(call kap-fixed-metal,inlist_gs98)
	$(call kap-co-enhanced,inlist_gs98_CO)
	$(call kap-fixed-metal,inlist_gs98_aFe_m2)
	$(call kap-fixed-metal,inlist_gs98_aFe_p2)
	$(call kap-fixed-metal,inlist_gs98_aFe_p3)
	$(call kap-fixed-metal,inlist_gs98_aFe_p4)
	$(call kap-co-enhanced,inlist_gs98_aFe_p4_CO)
	$(call kap-fixed-metal,inlist_gs98_aFe_p6)
	$(call kap-fixed-metal,inlist_gs98_aFe_p8)

	$(call kap-oplib,OPLIB_GS98_LOG_1194_25E)
	$(call kap-oplib,OPLIB_AGSS09_LOG_1194_25E)
	$(call kap-oplib,OPLIB_AAG21_LOG_1194_25E)
	$(call kap-oplib,OPLIB_MB22_LOG_1194_25E)

	$(call kap-fixed-metal,inlist_lowT_fa05_mb22)

	cp -r $(BUILD_DIR_kap-preprocessor)/kap_input_data/wichita/AAG21_lowT_MESA_tables/*  $(BUILD_DIR_kap-preprocessor)/data/kap_data/
	cp $(MODULE_PATH_kap-preprocessor)/condtabl.data $(BUILD_DIR_kap-preprocessor)/data/kap_data/

	touch $@

$(BUILD_DIR_kap-preprocessor)/AESOPUS_AGSS09.h5: $(MODULE_PATH_kap-preprocessor)/AESOPUS/aesopus.py $(MODULE_PATH_kap-preprocessor)/AESOPUS/AGSS09.yml $(BUILD_DIR_kap-preprocessor)/ags09/.extract-completed
	cd $(BUILD_DIR_kap-preprocessor); python $(MODULE_PATH_kap-preprocessor)/AESOPUS/aesopus.py $(MODULE_PATH_kap-preprocessor)/AESOPUS/AGSS09.yml

build-aesopus: $(BUILD_DIR_kap-preprocessor)/AESOPUS_AGSS09.h5

kap-export-data: $(BUILD_DIR_kap-preprocessor)/.data-build-completed $(BUILD_DIR_kap-preprocessor)/AESOPUS_AGSS09.h5
	rm -f $(MODULE_PATH_kap)/kap_data.tar $(MODULE_PATH_kap)/kap_data.tar.xz $(MODULE_PATH_kap)/AESOPUS_AGSS09.h5
	tar -cRf $(MODULE_PATH_kap)/kap_data.tar -C $(BUILD_DIR_kap-preprocessor)/data kap_data
	xz $(MODULE_PATH_kap)/kap_data.tar
	cp $(BUILD_DIR_kap-preprocessor)/AESOPUS_AGSS09.h5 $(MODULE_PATH_kap)

.PHONY: kap-export-data
