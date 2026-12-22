ifeq ($(DYNAMIC),yes)
  UNAME := $(shell uname)
  LIB_TOOL := $(LIB_TOOL_DYNAMIC)
  LIB_TOOL_ARGS := $(call map,convert-linker-rpath,$(INTERNAL_DEPENDS_ON)) $(LIB_DEP_ARGS)
  LIB_TOOL_DEPS := $(sort $(foreach DEP_MODULE,$(INTERNAL_DEPENDS_ON),$($(DEP_MODULE)_REC_OBJ_OUT)))
  ifeq ($(UNAME),Linux)
    LIB_EXT := so
  else ifeq ($(UNAME),Darwin)
    LIB_EXT := dylib
    # TODO: fix for multiple libs
    LIB_TOOL_ARGS += -install_name @rpath/lib$(MODULE_NAME).$(LIB_EXT)
  else
    $(warning unknown OS type, library extension could be wrong)
    LIB_EXT := so
  endif
else
  LIB_EXT := a
  LIB_TOOL := $(LIB_TOOL_STATIC)
  LIB_TOOL_ARGS :=
  LIB_TOOL_DEPS :=
endif

ifeq ($(LIB_NAMES),)
  LIB_NAMES := $(MODULE_NAME)
endif
LIB_NAMES_$(MODULE_NAME) := $(LIB_NAMES)
OBJ_OUT := $(patsubst %,$(BUILD_DIR_MODULE)/lib/lib%.$(LIB_EXT),$(LIB_NAMES))
INSTALL_COMMANDS += $(MODULE_NAME)-install-lib

define lib
$(OBJ_OUT): $(OBJS) $(BUILD_DIR_MODULE)/pkg-config-libs $(LIB_TOOL_DEPS) | $(BUILD_DIR_MODULE)/lib/.
	$(LIB_TOOL) $(OBJ_OUT) $(OBJS) $(LIB_TOOL_ARGS)
endef

ifeq ($(MANUAL_LIB),)
  $(eval $(lib))
endif

include $(MAKE_DIR)/pkg-config.mk

