ifeq ($(MESA_DIR),)
  $(error MESA_DIR environment variable is not set)
endif

include $(MESA_DIR)/make/defaults-module.mk

MODULE_NAME := star
SRCS := test_contour.f90

# Exercise the private module built with star.
INCLUDE_DIRS = -I$(BUILD_DIR_)/star/modules

override SUBDIRS := const utils math mtx auto_diff num interp_1d interp_2d chem eos forum colors rates neu net kap ionization atm turb star_data star

include $(MAKE_DIR)/work.mk

run: $(OBJ_OUT)
	$(OBJ_OUT)

.PHONY: run
