FLAGS_DEPS :=

FLAGS_CODE_SANITY := \
  -Wall \
  -Wextra \
  -Wno-unused-label \
  -Wno-unused-parameter \
  -D_FORTIFY_SOURCE=2 \
  -fPIC \

FFLAGS_FP_SANITY :=
ifeq ($(WITH_FPE_CHECKS),yes)
FFLAGS_FP_SANITY += -ffpe-trap=invalid,overflow,zero -finit-real=snan
endif
FFLAGS_FORTRAN_SANITY := -std=f2008 -ffree-line-length-none -ffixed-line-length-none -Wno-unused-dummy-argument -Wno-compare-reals -Wno-do-subscript
FFLAGS_TRAMPOLINE := -ftrampoline-impl=heap
FLAGS_REPRO := -ffp-contract=off
FFLAGS_PREPROCESSOR := -cpp

ifeq ($(MODULE_PROFILE),)
  MODULE_PROFILE := $(PROFILE)
endif

ifeq ($(MODULE_PROFILE),release)
  FLAGS_OPT := -O2
  FLAGS_DEBUG :=
else ifeq ($(MODULE_PROFILE),release-with-dbg-info)
  FLAGS_OPT := -O2
  FLAGS_DEBUG := -ggdb
else ifeq ($(MODULE_PROFILE),debug)
  FLAGS_OPT := -Og
  FLAGS_DEBUG := -ggdb
else
  $(error Unknown or unset PROFILE)
endif

ifeq ($(WITH_OPENMP),yes)
  FLAGS_OPENMP := -fopenmp
else
  FLAGS_OPENMP :=
endif

# no-sign-zero only affects output formatting
FFLAGS_COMPAT := -fno-sign-zero
FFLAGS_FREE := -ffree-form -fimplicit-none
FFLAGS_FIXED := -ffixed-form

define pkg-config-flags
$(BUILD_DIR_MODULE)/pkg-config-cflags: | $(BUILD_DIR_MODULE)/.
	echo "$$(call pkg-config,--cflags,$(EXTERNAL_DEPENDS_ON))" > $$@

$(BUILD_DIR_MODULE)/pkg-config-libs: | $(BUILD_DIR_MODULE)/.
	echo "$$(call pkg-config, --libs,$($(MODULE_NAME)_REC_EXTERNAL_DEPENDS_ON))" > $$@
endef

$(eval $(pkg-config-flags))

define include-flags
  -I$(BUILD_DIR_$(1))/include
endef

FLAGS_DEPS := `cat $(BUILD_DIR_MODULE)/pkg-config-cflags` $(call map,include-flags,$(INTERNAL_DEPENDS_ON)) $(addprefix -I$(MODULE_PATH)/,$(INCLUDE_DIRS))
LIB_DEP_ARGS := `cat $(BUILD_DIR_MODULE)/pkg-config-libs`

ifeq ($(WITH_COVERAGE),yes)
  FLAGS_COVERAGE := --coverage
else
  FLAGS_COVERAGE :=
endif

FFLAGS_SHARED  := \
  $(FLAGS_CODE_SANITY) \
  $(FFLAGS_FP_SANITY) \
  $(FFLAGS_FORTRAN_SANITY) \
  $(FFLAGS_TRAMPOLINE) \
  $(FLAGS_REPRO) \
  $(FFLAGS_PREPROCESSOR) \
  $(FLAGS_OPT) \
  $(FLAGS_DEBUG) \
  $(FLAGS_OPENMP) \
  $(FFLAGS_COMPAT) \
  $(FLAGS_DEPS) \
  $(FLAGS_COVERAGE)
FFLAGS_FIXED := $(FFLAGS_SHARED) $(FFLAGS_FIXED) $(FFLAGS)
_FFLAGS := $(FFLAGS_SHARED) $(FFLAGS_FREE) $(FFLAGS)
_CFLAGS := $(FLAGS_CODE_SANITY) $(FLAGS_REPRO) $(FLAGS_OPT) $(FLAGS_DEBUG) $(FLAGS_DEPS) $(FLAGS_OPENMP) $(FLAGS_COVERAGE) $(CFLAGS)

$(MODULE_NAME)_PREPROCESS := gfortran -cpp -E
$(MODULE_NAME)_FCOMPILE := gfortran $(_FFLAGS) -c
$(MODULE_NAME)_FCOMPILE_MODULE := gfortran $(_FFLAGS) -w -c -fsyntax-only
$(MODULE_NAME)_FCOMPILE_FIXED := gfortran $(FFLAGS_FIXED) -c
$(MODULE_NAME)_FCOMPILE_MODULE_FIXED:= gfortran $(FFLAGS_FIXED) -w -c -fsyntax-only
$(MODULE_NAME)_CCOMPILE := gcc $(_CFLAGS) -c
LIB_TOOL_STATIC := ar rcs
LIB_TOOL_DYNAMIC := gfortran -shared $(FLAGS_OPENMP) $(FLAGS_COVERAGE) -o
EXECUTABLE := gfortran $(FLAGS_OPENMP) $(FLAGS_COVERAGE)
