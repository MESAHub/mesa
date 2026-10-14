# TODO: fixup for multiple modules!
$(MODULE_NAME)-install-pkgconfig:
	install -pd $(PREFIX)/lib/pkgconfig
	install -pm 644 $(PKG_CONFIG) $(PREFIX)/lib/pkgconfig

$(MODULE_NAME)-install-lib:
	install -pd $(PREFIX)/lib
	install -p $(OBJ_OUT) $(PREFIX)/lib

$(MODULE_NAME)-install-exec:
	install -pd $(PREFIX)/bin
	install -p $(OBJ_OUT) $(PREFIX)/bin

INSTALL_INCLUDES_BUILD := $(addprefix $(BUILD_DIR_MODULE)/include/,$(notdir $(INSTALL_INCLUDES) $(MODULES)))

$(MODULE_NAME)_INSTALL_INCLUDES_BUILD := $(addprefix $(BUILD_DIR_MODULE)/include/,$(notdir $(INSTALL_INCLUDES)))

$(MODULE_NAME)-install-includes:
	install -pd $(PREFIX)/include
	if [ "$(INSTALL_INCLUDES_BUILD)" ]; then \
	  for f in "$(INSTALL_INCLUDES_BUILD)"; do \
	    install -pm 644 $$f $(PREFIX)/include; \
	  done; \
	fi

INSTALL_COMMANDS += $(MODULE_NAME)-install-includes
