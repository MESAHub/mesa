include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := chem-preprocessor
SRCS := src/chem_support.f90 \
        src/create_table.f90
INTERNAL_DEPENDS_ON := const utils math
INCLUDE_DIRS := src
BINTYPE := executable

include $(MAKE_DIR)/Makefile

$(BUILD_DIR_chem-preprocessor)/chem-out/isotopes.data: $(OBJ_OUT) $(MODULE_PATH_chem-preprocessor)/inlist \
        $(MODULE_PATH_chem-preprocessor)/chem_input_data.tar.xz | $(BUILD_DIR_chem-preprocessor)/chem-out/. $(BUILD_DIR_chem-preprocessor)/chem-input/.
	tar -xf $(MODULE_PATH_chem-preprocessor)/chem_input_data.tar.xz --strip-components=1 -C $(BUILD_DIR_chem-preprocessor)/chem-input
	cp $(MODULE_PATH_chem-preprocessor)/inlist $(BUILD_DIR_chem-preprocessor)
	cd $(BUILD_DIR_chem-preprocessor); bin/chem-preprocessor inlist

chem-process-data: $(BUILD_DIR_chem-preprocessor)/chem-out/isotopes.data
	cp $< $(MODULE_PATH_chem)/data

.PHONY: chem-process-data
