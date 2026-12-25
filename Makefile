ifneq ($(IN_WORK),true)
  override MESA_DIR := $(CURDIR)
  export MESA_DIR
endif

MAKE_DIR ?= make
MAKEFLAGS += --no-builtin-rules
MAKEFLAGS += --no-builtin-variables

NOCOMPILE := $(if $(filter-out clean %-clean version-number,$(MAKECMDGOALS)),,$(MAKECMDGOALS))

include $(MAKE_DIR)/build-settings.mk
include $(MAKE_DIR)/helpers.mk
include $(MAKE_DIR)/subdirs.mk
include $(MAKE_DIR)/setup-builddir.mk
include $(MAKE_DIR)/version.mk

MODULE_TARGETS :=
TOOL_TARGETS :=

TYPE := module
include $(addprefix $(MESA_DIR)/,$(addsuffix /Makefile,$(SUBDIRS)))
TYPE := tool
include $(addprefix $(MESA_DIR)/,$(TOOLS))

print:
	@echo $($(VAR))

.PHONY: print

ifneq ($(IN_WORK),true)

clean:
	@rm -rf $(BUILD_DIR_)

all-build: $(MODULE_TARGETS)
all-extract-data: $(addsuffix -extract-data,$(MODULE_TARGETS))
all: all-build all-extract-data $(addsuffix -check,$(MODULE_TARGETS))
all-tools: $(filter-out free-eos-builder,$(TOOL_TARGETS))

.PHONY: all all-build all-extract-data all-tools $(MODULE_TARGETS) $(addsuffix -extract-data,$(MODULE_TARGETS)) $(addsuffix -check,$(MODULE_TARGETS)) $(addsuffix -install,$(MODULE_TARGETS)) $(TOOL_TARGETS) clean

.DEFAULT_GOAL := all
else

include $(MAKE_DIR)/defaults-module.mk

MODULE_NAME := $(MODULE_NAME_work)-work
EXEC_NAME := $(MODULE_NAME_work)
SRCS := $(SRCS_work)
INTERNAL_DEPENDS_ON := $(SUBDIRS)
EXTERNAL_DEPENDS_ON := $(EXTERNAL_DEPENDS_ON_work)
BINTYPE := executable
INCLUDE_DIRS := $(INCLUDE_DIRS_work)
MODULE_PATH := $(MODULE_PATH_work)
MODULE_MAKEFILE := $(MODULE_MAKEFILE_work)
MANUAL_DIRS := true
BUILD_DIR_MODULE := $(BUILD_DIR_work)

include $(MAKE_DIR)/Makefile

all: $(OBJ_OUT)
.DEFAULT_GOAL := $(MODULE_NAME)

.PHONY: all $(MODULE_TARGETS) $(addsuffix -extract-data,$(MODULE_TARGETS)) $(addsuffix -check,$(MODULE_TARGETS)) $(addsuffix -install,$(MODULE_TARGETS)) $(TOOL_TARGETS) clean

endif

.DELETE_ON_ERROR:
.SHELLFLAGS := -eu -c
