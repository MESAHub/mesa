MODULE_SUBDIR := modules
MODULE_DIR := $(BUILD_DIR_MODULE)/$(MODULE_SUBDIR)
SCRATCH_DIR := $(BUILD_DIR_MODULE)/scratch

escape = '$(subst ','\'',$(1))'

define to_obj_ext
  $(patsubst %.f90,%.o, \
  $(patsubst %.F90,%.o, \
  $(patsubst %.f,%.o,	\
  $(patsubst %.c,%.o,	\
  $(addprefix $(BUILD_DIR_MODULE)/, $(1) \
  )))))
endef

OBJS := $(call to_obj_ext,$(SRCS) $(SRCS_GENERATED))

ifneq ($(SRCS_CHECK),)
    OBJS_CHECK := $(call to_obj_ext,$(SRCS_CHECK) $(SRCS_CHECK_GENERATED))
else
    OBJS_CHECK :=
endif

$(MODULE_NAME)_MODULES := $(addprefix $$$$(BUILD_DIR_$(MODULE_NAME))/include/,$(MODULES))
$(MODULE_NAME)_INSTALL_INCLUDES_BUILD := $(addprefix $$$$(BUILD_DIR_$(MODULE_NAME))/include/,$(INC))

FORTRAN_SOURCES := $(filter-out %.c, $(addprefix $(MODULE_PATH)/,$(SRCS) $(SRCS_CHECK)) $(addprefix $(BUILD_DIR_MODULE)/,$(SRCS_GENERATED) $(SRCS_CHECK_GENERATED)))

# Force early evaluation of variables
define scan-depends
$(BUILD_DIR_MODULE)/depend : $(MAKE_DIR)/gen-compile-tree $(MODULE_PATH)/$(MODULE_MAKEFILE) $(FORTRAN_SOURCES) $(foreach DEP,$(INTERNAL_DEPENDS_ON),$($(DEP)_INSTALL_INCLUDES_BUILD)) | $(BUILD_DIR_MODULE)/. $(foreach DEP,$(INTERNAL_DEPENDS_ON),$(BUILD_DIR_${DEP})/include/.)
	MODULE_NAME=$(call escape,$(MODULE_NAME)) \
	MODULE_PATH=$(call escape,$(MODULE_PATH)) \
	BUILD_DIR=$(call escape,$(BUILD_DIR_MODULE)) \
	MODULE_INCLUDE_LOCS=$(call escape,$(INCLUDE_DIRS)) \
	DEP_PROVIDED_MODULES=$(call escape,$(foreach DEP,$(INTERNAL_DEPENDS_ON),$($(DEP)_MODULES))) \
	DEP_MODULES_INCLUDE=$(call escape,$(foreach DEP,$(INTERNAL_DEPENDS_ON),$(DEP):$(BUILD_DIR_${DEP})/include)) \
	SRCS=$(call escape,$(filter-out %.c,$(SRCS) $(SRCS_CHECK))) \
	SRCS_GENERATED=$(call escape,$(filter-out %.c,$(SRCS_GENERATED) $(SRCS_CHECK_GENERATED))) \
	$(MAKE_DIR)/gen-compile-tree > $(BUILD_DIR_MODULE)/depend
endef

$(eval $(scan-depends))

define install-include-file
$(BUILD_DIR_MODULE)/include/$(notdir $(1)): $(MODULE_PATH)/$(1) | $(BUILD_DIR_MODULE)/include/.
	cp $$^ $$@

endef

define install-modules
$(BUILD_DIR_MODULE)/include/$(1): $(BUILD_DIR_MODULE)/modules/$(1) | $(BUILD_DIR_MODULE)/include/.
	cp $$^ $$@

endef

$(foreach INC,$(INSTALL_INCLUDES),$(eval $(call install-include-file,$(INC))))
$(foreach MOD,$(MODULES),$(eval $(call install-modules,$(MOD))))

include $(BUILD_DIR_MODULE)/depend

# Rule specific variables get filled too late for variable expansion
# in dependencies. The following option enables a second round of
# expansions when these variables are set.
.SECONDEXPANSION:

define c
$(BUILD_DIR_MODULE)/%.o: $(MODULE_PATH)/%.c $(BUILD_DIR_MODULE)/pkg-config-cflags | $$$$(@D)/.
	$($(MODULE_NAME)_CCOMPILE) $$< -o $$@
endef

$(eval $(c))
