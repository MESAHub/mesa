PKG_CONFIG := $(BUILD_DIR_MODULE)/lib/pkgconfig/mesa-$(MODULE_NAME).pc
PKG_CONFIG_$(MODULE_NAME) := $(PKG_CONFIG)
INSTALL_COMMANDS += $(MODULE_NAME)-install-pkgconfig

$(MODULE_NAME): $(PKG_CONFIG)

define write-pkg-config
$(PKG_CONFIG): $(OBJ_OUT) $(BUILD_DIR_MODULE)/pkg-config-libs $(DATA_DIR)/version_number $(MAKE_DIR)/pkg-config.mk \
    $(foreach DEP,$(INTERNAL_DEPENDS_ON),$(PKG_CONFIG_$(DEP))) | $(BUILD_DIR_MODULE)/lib/pkgconfig/. $(BUILD_DIR_MODULE)/include/.
	printf '%s\n' \
	  'prefix=$$$${pcfiledir}/../..' '' \
	  "Version: $(or $(VERSION),`cat $(DATA_DIR)/version_number`)" \
	  'Name: mesa-$(MODULE_NAME)' \
	  'Description: MESA $(MODULE_NAME) module' \
	  'Requires.private: $(addprefix mesa-,$(INTERNAL_DEPENDS_ON))' \
	  'Cflags: -I$$$${prefix}/include' \
	  'Libs: -L$$$${prefix}/lib $(addprefix -l,$(LIB_NAMES)) -Wl,-rpath,$$$${prefix}/lib' \
	  "Libs.private: `cat $(BUILD_DIR_MODULE)/pkg-config-libs`" > $$@
endef

$(eval $(write-pkg-config))
