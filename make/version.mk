$(DATA_DIR)/version_number:
	@git describe --tags --dirty --always > $(DATA_DIR)/version_number
