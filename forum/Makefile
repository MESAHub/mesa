include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := forum
SRCS :=
SRCS_CHECK :=
INTERNAL_DEPENDS_ON :=
EXTERNAL_DEPENDS_ON := hdf5_fortran
BINTYPE := lib
INCLUDE_DIRS :=
MANUAL_LIB := yes

# Testing

CHECK_RESULTS_GOLDEN := test/test_output

# Install

MODULES := forum_m.mod
INSTALL_INCLUDES :=

include $(MAKE_DIR)/Makefile

ifeq ($(PROFILE),debug)
  FORUM_DEBUG = yes
else
  FORUM_DEBUG = false
endif

ifeq ($(MESASDK_ROOT),)
  FPP=./fypp_deps
else
  FPP= PYTHONPATH=$(MESASDK_ROOT)/lib/python ./fypp_deps
endif

BUILD_DIR_FORUM_BUILD := $(BUILD_DIR_MODULE)/src
forum-install-includes $(BUILD_DIR_FORUM_BUILD)/build-complete: $(BUILD_DIR_MODULE)/include/forum.inc

define forum-expand

$(BUILD_DIR_FORUM_BUILD)/.extract-completed: $(MODULE_PATH)/forum-1.2.3.tar.gz | $(BUILD_DIR_MODULE)/.
	rm -rf $(BUILD_DIR_FORUM_BUILD)
	mkdir -p $(BUILD_DIR_FORUM_BUILD)
	tar --strip-components=1 -xf $$< -C $(BUILD_DIR_FORUM_BUILD)
	touch $$@

$(BUILD_DIR_MODULE)/include/forum.inc: $(BUILD_DIR_FORUM_BUILD)/.extract-completed | $(BUILD_DIR_MODULE)/include/.
	cp $(BUILD_DIR_FORUM_BUILD)/src/include/forum.inc $$@

$(BUILD_DIR_FORUM_BUILD)/build-complete: $(BUILD_DIR_FORUM_BUILD)/.extract-completed
	$$(MAKE) -C $(BUILD_DIR_FORUM_BUILD) SHARED=$(DYNAMIC) DEBUG=$(FORUM_DEBUG) OMP=$(WITH_OPENMP) FPE=no VERSION_CHECK=passed FPP="$(FPP)"
	touch $$@

$(OBJ_OUT): $(BUILD_DIR_FORUM_BUILD)/build-complete | $(BUILD_DIR_MODULE)/lib/.
	cp $(BUILD_DIR_FORUM_BUILD)/build/$$(notdir $$@) $$@

$(BUILD_DIR_MODULE)/modules/forum_m.mod: $(BUILD_DIR_FORUM_BUILD)/build-complete | $(BUILD_DIR_MODULE)/modules/.
	cp $(BUILD_DIR_FORUM_BUILD)/build/$$(notdir $$@) $$@

forum-check: $(BUILD_DIR_FORUM_BUILD)/build-complete
	cd $(MODULE_PATH)/test; $(abspath $(BUILD_DIR_FORUM_BUILD))/build/test_order > $(abspath $(CHECK_RESULTS))
	diff -b $(CHECK_RESULTS) $(MODULE_PATH)/$(CHECK_RESULTS_GOLDEN)

endef

$(eval $(forum-expand))
