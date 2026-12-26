ifneq ($(BUILD_SETTINGS_LOADED),yes)

BUILD_DIR ?= build
COMPILER ?= gfortran
PROFILE ?= release-with-dbg-info
DYNAMIC ?= no
WITH_OPENMP ?= yes
WITH_CRLIBM ?= yes
ifeq ($(MESA_FPE_CHECKS_ON),1)
WITH_FPE_CHECKS ?= yes
else
WITH_FPE_CHECKS ?= no
endif
WITH_GYRE ?= yes
WITH_ADIPLS ?= yes
WITH_PGSTAR ?= yes
WITH_COVERAGE ?= no
PREFIX ?= .
BUILD_DIR ?= build
DATA_DIR ?= $(MESA_DIR)/data

ifneq ($(MESASDK_ROOT),)
  ifeq ($(WITH_CRLIBM),yes)
    PKG_CONFIG_FLAGS += --define-variable=math_slot=crmath
  else
    PKG_CONFIG_FLAGS += --define-variable=math_slot=default
  endif
endif
BUILD_SETTINGS_LOADED := yes
endif
