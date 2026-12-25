CHECKER := $(BUILD_DIR_MODULE)/bin/checker
CHECK_RESULT_DIR := $(BUILD_DIR_MODULE)
CHECK_RESULTS := $(CHECK_RESULT_DIR)/check-results

define map
  $(foreach v,$(2),$(call $(1),$(v)))
endef

define load-lib
  -l$(1)
endef

define convert-linker
  -L$(BUILD_DIR_$(1))/lib $(call map,load-lib,$(LIB_NAMES_$(1)))
endef

define convert-linker-rpath
-L$(BUILD_DIR_$(1))/lib -Wl,-rpath,`perl -e 'use Cwd; print Cwd::realpath("$(BUILD_DIR_$(1))/lib")'` $(call map,load-lib,$(LIB_NAMES_$(1)))
endef

define convert-deps
  $(addprefix $(BUILD_DIR_$(1))/lib/,$(LIB_NAMES_$(1)))
endef

ifeq ($(DYNAMIC),yes)
  LINKER_ARGS := convert-linker-rpath
else
  LINKER_ARGS := convert-linker
endif

define check

$(CHECKER): $($(MODULE_NAME)_REC_OBJ_OUT) $(OBJS_CHECK) $(BUILD_DIR_MODULE)/pkg-config-libs | $(BUILD_DIR_MODULE)/bin/.
	$(EXECUTABLE) -o $(CHECKER) $(OBJS_CHECK) $(call map,$(LINKER_ARGS),$(MODULE_NAME) $($(MODULE_NAME)_REC_INTERNAL_DEPENDS_ON)) $(LIB_DEP_ARGS)

ifneq ($(OBJS_CHECK),)
  $(CHECK_RESULTS) : $(CHECKER) $($(MODULE_NAME)_REC_EXTRACT_DATA) $(DATA_DIR)/version_number | $(CHECK_RESULT_DIR)/.
	cd $(MODULE_PATH)/test; $(abspath $(CHECKER)) | $(CHECK_FILTER_PROG) > $(abspath $(CHECK_RESULTS))
	@echo '$(CHECK_DIFF_PROG) $(CHECK_RESULTS) $(CHECK_RESULTS_GOLDEN)'; $(CHECK_DIFF_PROG) $(CHECK_RESULTS) $(MODULE_PATH)/$(CHECK_RESULTS_GOLDEN) || \
	  (export EC=$$$$?; \
	  cp $(CHECK_RESULTS) $(CHECK_RESULTS).fail; \
	  echo "Testing $(MODULE_NAME) failed, test output can be found in `perl -e "use Cwd; print Cwd::realpath('$(CHECK_RESULTS).fail')"`"; \
	  exit $$$$EC)

  $(MODULE_NAME)-check: $(CHECK_RESULTS)
else
  $(MODULE_NAME)-check:
endif
endef

$(eval $(check))
