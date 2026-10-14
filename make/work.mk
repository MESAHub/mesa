MAKE_DIR := $(MESA_DIR)/make
BUILD_DIR := $(MESA_DIR)/build
IN_WORK := true
MODULE_PATH := .

include $(MAKE_DIR)/helpers.mk

MODULE_PATH_work := $(MODULE_PATH)
BUILD_DIR_work := $(MODULE_PATH)/build

$(BUILD_DIR_work)/.:
	mkdir -p $@

$(BUILD_DIR_work)%/.:
	mkdir -p $@

clean:
	@rm -rf $(BUILD_DIR_work)

.PHONY: clean

MODULE_NAME_work := $(MODULE_NAME)
SRCS_work := $(SRCS)
EXTERNAL_DEPENDS_ON_work := $(EXTERNAL_DEPENDS_ON)
INCLUDE_DIRS_work := $(INCLUDE_DIRS)
MODULE_PATH_work := $(MODULE_PATH)
MODULE_MAKEFILE_work := Makefile

include $(MAKE_DIR)/../Makefile
