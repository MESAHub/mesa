define clean-comp
  $(shell perl -e 'use Cwd; use File::Spec; print File::Spec->abs2rel(Cwd::realpath("$1"))' )
endef

define pkg-config-inner
  ifneq ($(2),)
    TMP_VAR := $$(shell pkg-config $(PKG_CONFIG_FLAGS) $(1) $(2) || echo "failed")
    ifeq ($$(TMP_VAR),failed)
      $$(warning PKG_CONFIG_PATH is $$(PKG_CONFIG_PATH))
      $$(error pkg-config failed to find some of $(2), check PKG_CONFIG_PATH is correct)
    endif
  else
    TMP_VAR :=
  endif
endef

define pkg-config
  $(eval $(call pkg-config-inner,$(1),$(2)))$(TMP_VAR)
endef

# Makes modules unique, but keeps order from back to front as required by the linker
define make-linker-happy
  $(if $1,$(call make-linker-happy,$(filter-out $(lastword $1),$1)) $(lastword $1))
endef
