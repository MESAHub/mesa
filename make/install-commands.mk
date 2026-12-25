ifeq ($(BINTYPE),lib)
$(MODULE_NAME)-install-pkgconfig: $(PKG_CONFIG)
	install -pd $(PREFIX)/lib/pkgconfig
	install -pm 644 $< $(PREFIX)/lib/pkgconfig

$(MODULE_NAME)-install-lib: $(OBJ_OUT)
	install -pd $(PREFIX)/lib
	install -p $^ $(PREFIX)/lib

else ifeq ($(BINTYPE),executable)
$(MODULE_NAME)-install-exec: $(OBJ_OUT)
	install -pd $(PREFIX)/bin
	install -p $< $(PREFIX)/bin
endif

INSTALL_INCLUDES_BUILD := $(addprefix $(BUILD_DIR_MODULE)/include/,$(notdir $(INSTALL_INCLUDES) $(MODULES)))

$(MODULE_NAME)_INSTALL_INCLUDES_BUILD := $(addprefix $(BUILD_DIR_MODULE)/include/,$(notdir $(INSTALL_INCLUDES)))

ifneq ($(INSTALL_INCLUDES_BUILD),)
$(MODULE_NAME)-install-includes: $(INSTALL_INCLUDES_BUILD)
	install -pd $(PREFIX)/include
	install -pm 644 $^ $(PREFIX)/include

INSTALL_COMMANDS += $(MODULE_NAME)-install-includes
endif
