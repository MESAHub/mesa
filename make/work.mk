# Makefile sanity
MAKEFLAGS += --no-builtin-rules
MAKEFLAGS += --no-builtin-variables

.DELETE_ON_ERROR:
.SHELLFLAGS := -eu -c
.DEFAULT_GOAL := all
.PHONY: clean all

NOCOMPILE := $(filter clean,$(MAKECMDGOALS))

include $(MAKE_DIR)/subdirs.mk
include $(MAKE_DIR)/helpers.mk

include $(MAKE_DIR)/setup-builddir.mk

BUILD_DIR_MODULE := $(call clean-comp,$(shell echo $(dir $(firstword $(MAKEFILE_LIST))) | sed "s|/$$||")/$(BUILD_DIR))

$(BUILD_DIR_MODULE)/.:
	mkdir -p $@

$(BUILD_DIR_MODULE)%/.:
	mkdir -p $@

INTERNAL_DEPENDS_ON += $(SUBDIRS)
INCLUDE_DIRS ?=

ifeq ($(NOCOMPILE),)
  # Only the dependencies need to come from the original build dir
  include $(MAKE_DIR)/setup-depends.mk

  ifeq ($(MODULE_NAME),)
    $(error Missing module name)
  endif

  ifeq ($(COMPILER),gfortran)
    include $(MAKE_DIR)/compile-settings-gnu.mk
  else
    $(error Unknown or unset COMPILER)
  endif

  ALL_DEPS += $(foreach dir,$(patsubst mesa-%,%,$(INTERNAL_DEPENDS_ON)),$(subst %,$(dir),$(BUILD_DIR_)/%/lib/pkgconfig/mesa-%.pc))

  include $(MAKE_DIR)/compile.mk
  ifeq ($(LTO_OBJECTS),yes)
    # Give GCC the module objects directly. Keep work replacements out of the list.
    lto_package := $(filter mesa-$(MODULE_NAME),$(INTERNAL_DEPENDS_ON))
    lto_libs := $(call pkg-config,--libs-only-l --static,$(lto_package))
    lto_modules := $(filter $(SUBDIRS),$(patsubst -l%,%,$(lto_libs)))
    lto_objects := $(foreach m,$(lto_modules),$(call pkg-config,--variable=lto_objects,mesa-$(m)))
    lto_skip := $(addprefix %/,$(notdir $(OBJS) $(LTO_EXCLUDE)))
    LIB_DEP_ARGS := $(addprefix $(BUILD_DIR_)/,$(filter-out $(lto_skip),$(lto_objects))) $(LIB_DEP_ARGS)
  endif
  include $(MAKE_DIR)/link-exec.mk

  all: $(OBJ_OUT)
endif

clean:
	@rm -rf $(BUILD_DIR_MODULE)
