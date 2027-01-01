PKG_CONFIG := $(BUILD_DIR_MODULE)/lib/pkgconfig/mesa-$(MODULE_NAME).pc
INSTALL_COMMANDS += $(MODULE_NAME)-install-pkgconfig

define write-pkg-config

define PKG_CONFIG_CONTENTS_$(MODULE_NAME)
prefix=$$$${pcfiledir}/../..

Version: $(VERSION)
Name: mesa-$(MODULE_NAME)
Description: MESA $(MODULE_NAME) module
Cflags: -I$$$${prefix}/include
Libs: -L$$$${prefix}/lib $(addprefix -l,$(LIB_NAMES)) -Wl,-rpath,$$$${prefix}/lib
Libs.private: $(call map,convert-linker,$(MODULE_NAME) $($(MODULE_NAME)_REC_INTERNAL_DEPENDS_ON)) $(LIB_DEP_ARGS)
endef


export $(PKG_CONFIG): PKG_CONFIG_CONTENTS_$(MODULE_NAME)
$(PKG_CONFIG): $(OBJ_OUT) $(BUILD_DIR_MODULE)/pkg-config-libs | $(BUILD_DIR_MODULE)/lib/pkgconfig/. $(BUILD_DIR_MODULE)/include/.
	echo "$$$${PKG_CONFIG_CONTENTS_$(MODULE_NAME)}" > $$@

endef

$(eval $(write-pkg-config))
