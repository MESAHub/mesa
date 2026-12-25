ifeq ($(IN_WORK),true)
  BUILD_DIR_ := $(MESA_DIR)/$(BUILD_DIR)
else
  BUILD_DIR_ := $(BUILD_DIR)
endif

$(BUILD_DIR_):
	mkdir -p $@

$(BUILD_DIR_)%/.:
	mkdir -p $@
