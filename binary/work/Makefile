ifeq ($(MESA_DIR),)
  $(error MESA_DIR environment variable is not set)
endif

MODULE_NAME := binary
SRCS := \
   src/binary_run.f90 \
   src/run_star_extras.f90 \
   src/run_binary_extras.f90 \

include $(MESA_DIR)/make/work.mk

run: $(OBJ_OUT)
	@date "+DATE: %Y-%m-%d%nTIME: %H:%M:%S"
	@$(OBJ_OUT)
	@date "+DATE: %Y-%m-%d%nTIME: %H:%M:%S"

.PHONY: run
