MAKE_DIR := $(MESA_DIR)/make
BUILD_DIR ?= build

# The same relative path is used under the work directory and MESA_DIR.
ifneq ($(filter /% ..,$(BUILD_DIR) $(subst /, ,$(BUILD_DIR))),)
  $(error BUILD_DIR must be a relative path inside the work directory)
endif

IN_WORK := true
MODULE_PATH := .
BUILD_DIR_work := $(MODULE_PATH)/$(BUILD_DIR)

$(BUILD_DIR_work)/.:
	mkdir -p $@

$(BUILD_DIR_work)%/.:
	mkdir -p $@

clean:
	@rm -rf "$(BUILD_DIR_work)"

.PHONY: clean

MODULE_NAME_work := $(MODULE_NAME)
SRCS_work := $(SRCS)
EXTERNAL_DEPENDS_ON_work := $(EXTERNAL_DEPENDS_ON)
INCLUDE_DIRS_work := $(INCLUDE_DIRS)
MODULE_PATH_work := $(MODULE_PATH)
MODULE_MAKEFILE_work := Makefile

include $(MESA_DIR)/Makefile
