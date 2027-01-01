ifeq ($(MESA_DIR),)
  $(error MESA_DIR environment variable is not set)
endif

MODULE_NAME := test-memory
SRCS := \
   src/test_memory.f90 \

include $(MESA_DIR)/make/work.mk

run: $(OBJ_OUT)
	@date "+DATE: %Y-%m-%d%nTIME: %H:%M:%S"
	@$(OBJ_OUT)
	@date "+DATE: %Y-%m-%d%nTIME: %H:%M:%S"

.PHONY: run
