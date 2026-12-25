include $(MAKE_DIR)/defaults-module.mk

# Build

MODULE_NAME := gyre

ifeq ($(WITH_GYRE),yes)
SRCS :=
SRCS_CHECK := test/src/test_gyre.f90
INTERNAL_DEPENDS_ON := forum const
EXTERNAL_DEPENDS_ON := hdf5_fortran lapack95 lapack blas
CHECK_RESULTS_GOLDEN := test/test_output
CHECK_DIFF_PROG := ndiff -quiet -relerr 1.0e-6
BINTYPE := lib
LIB_NAMES := gyre_mesa gyre
MANUAL_LIB := yes

ifeq ($(WITH_CRLIBM),yes)
  EXTERNAL_DEPENDS_ON += crmath
endif

else

SRCS := public/gyre_mesa_m_stub.f90
SRCS_CHECK :=
INTERNAL_DEPENDS_ON := forum
EXTERNAL_DEPENDS_ON :=
CHECK_RESULTS_GOLDEN :=
BINTYPE := lib

endif

INCLUDE_DIRS :=
INSTALL_INCLUDES :=
MODULES := gyre_mesa_m.mod

include $(MAKE_DIR)/Makefile

ifeq ($(WITH_GYRE),yes)

ifeq ($(PROFILE),debug)
  GYRE_DEBUG = yes
else
  GYRE_DEBUG = false
endif

BUILD_DIR_GYRE_BUILD := $(BUILD_DIR_MODULE)/src

define gyre-expand

$(BUILD_DIR_GYRE_BUILD)/.extract-completed: $(MODULE_PATH)/gyre-9.1.1.tar.gz | $(BUILD_DIR_MODULE)/.
	rm -rf $(BUILD_DIR_GYRE_BUILD)
	mkdir -p $(BUILD_DIR_GYRE_BUILD)
	tar --strip-components=1 -xf $$< -C $(BUILD_DIR_GYRE_BUILD)
	touch $$@

$(BUILD_DIR_GYRE_BUILD)/build-complete: $(BUILD_DIR_GYRE_BUILD)/.extract-completed $(BUILD_DIR_forum)/lib/pkgconfig/mesa-forum.pc $(BUILD_DIR_forum)/include/forum_m.mod
	$$(MAKE) -C $(BUILD_DIR_GYRE_BUILD) SHARED=$(DYNAMIC) DEBUG=$(GYRE_DEBUG) OMP=$(WITH_OPENMP) \
		CRMATH=$(WITH_CRLIBM) FRONTENDS=no TOOLS=no EXTERNAL_FORUM=yes EXTERNAL_FORUM_PKG=mesa-forum IFACES=yes VERSION_CHECK=passed FPP="$(FPP)" PKG_CONFIG_PATH="$(shell perl -e "use Cwd; use File::Spec; print Cwd::realpath('$(BUILD_DIR_forum)')")/lib/pkgconfig:$(PKG_CONFIG_PATH)"
	touch $$@


$(OBJ_OUT): $(BUILD_DIR_GYRE_BUILD)/build-complete | $(BUILD_DIR_MODULE)/lib/.
	cp $(BUILD_DIR_GYRE_BUILD)/build/$$(notdir $$@) $$@

$(BUILD_DIR_MODULE)/modules/gyre_mesa_m.mod: $(BUILD_DIR_GYRE_BUILD)/build-complete | $(BUILD_DIR_MODULE)/modules/.
	cp $(BUILD_DIR_GYRE_BUILD)/build/$$(notdir $$@) $$@

gyre: $(PKG_CONFIG)

$(BUILD_DIR_MODULE)/test/src/test_gyre.o.anc: $(BUILD_DIR_MODULE)/include/gyre_mesa_m.mod
$(BUILD_DIR_MODULE)/test/src/test_gyre.o: $(BUILD_DIR_MODULE)/include/gyre_mesa_m.mod

endef

$(eval $(gyre-expand))

endif
