.PHONY: version-number
version-number: $(DATA_DIR)/version_number

$(DATA_DIR)/version_number:
	@git -C "$(MESA_DIR)" describe --tags --dirty --always > $@
