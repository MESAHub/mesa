# Don't forget to update the documentation when you change something here!

ifneq ($(MANUAL_DIRS),true)
BUILD_DIR_MODULE := $(BUILD_DIR_)/$(MODULE_NAME)
endif
BUILD_DIR_$(MODULE_NAME) := $(BUILD_DIR_MODULE)
MODULE_PATH_$(MODULE_NAME) := $(MODULE_PATH)

ifeq ($(TYPE),module)
  MODULE_TARGETS += $(MODULE_NAME)
else ifeq ($(TYPE),tool)
  TOOL_TARGETS += $(MODULE_NAME)
endif

ifeq ($(NOCOMPILE),)
  include $(MAKE_DIR)/setup-depends.mk

  ifeq ($(MODULE_NAME),)
    $(error Missing module name)
  endif

  ifeq ($(COMPILER),gfortran)
    include $(MAKE_DIR)/compile-settings-gnu.mk
  else
    $(error Unknown or unset COMPILER)
  endif

  include $(MAKE_DIR)/compile.mk

  ifeq ($(BINTYPE), lib)
    include $(MAKE_DIR)/link-library.mk
  else ifeq ($(BINTYPE), executable)
    include $(MAKE_DIR)/link-exec.mk
  else ifeq ($(BINTYPE), manual)
  else
    $(error Unknown or unset BINTYPE)
  endif

  include $(MAKE_DIR)/install-commands.mk

  ifeq ($(DYNAMIC),yes)
  $(MODULE_NAME)_REC_OBJ_OUT := $(OBJ_OUT)
  else
  $(MODULE_NAME)_REC_OBJ_OUT := $(sort $(foreach DEP_MODULE,$(INTERNAL_DEPENDS_ON),$($(DEP_MODULE)_REC_OBJ_OUT)) $(OBJ_OUT))
  endif

  define module-targets
  $(MODULE_NAME): $(OBJ_OUT) $(INSTALL_INCLUDES_BUILD) $(DATA_DIR)/version_number

  $(MODULE_NAME)-install: $(INSTALL_COMMANDS)

  $(MODULE_NAME)-extract-data: $(EXTRACT_DATA_COMMANDS)
  endef

  $(eval $(module-targets))

  include $(MAKE_DIR)/check.mk

endif

define clean-target
$(MODULE_NAME)-clean:
	@rm -rf $(BUILD_DIR_MODULE)
endef

$(eval $(clean-target))
