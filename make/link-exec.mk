ifeq ($(EXEC_NAME),)
  EXEC_NAME := $(MODULE_NAME)
endif
OBJ_OUT := $(BUILD_DIR_MODULE)/bin/$(EXEC_NAME)
INSTALL_COMMANDS += $(MODULE_NAME)-install-exec

ifeq ($(DYNAMIC),yes)
  LINKER_ARGS := convert-linker-rpath
else
  LINKER_ARGS := convert-linker
endif

define exec
$(OBJ_OUT): $(OBJS) $(sort $(foreach DEP_MODULE,$(INTERNAL_DEPENDS_ON),$($(DEP_MODULE)_REC_OBJ_OUT))) $(sort $(foreach DEP_MODULE,$(INTERNAL_DEPENDS_ON),$($(DEP_MODULE)_REC_EXTRACT_DATA))) $(BUILD_DIR_MODULE)/pkg-config-libs $(DATA_DIR)/version_number | $(BUILD_DIR_MODULE)/bin/.
	$(EXECUTABLE) -o $(OBJ_OUT) $(OBJS) $(call map,$(LINKER_ARGS),$($(MODULE_NAME)_REC_INTERNAL_DEPENDS_ON)) $(LIB_DEP_ARGS)

endef

$(eval $(exec))
