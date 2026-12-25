SUBDIRS := const utils math mtx auto_diff num interp_1d interp_2d chem eos forum colors rates neu net gyre

ifeq ($(WITH_ADIPLS),yes)
  SUBDIRS += adipls
endif

SUBDIRS += kap ionization atm turb star_data star astero binary

TOOLS := atm/preprocessor/ck-read.mk atm/preprocessor/wd-tau25-create.mk atm/preprocessor/tau100-create.mk atm/preprocessor/table-merge.mk atm/preprocessor/table-create.mk atm/preprocessor/plot.mk chem/preprocessor/Makefile neu/plotter/Makefile eos/plotter/Makefile kap/plotter/Makefile kap/preprocessor/Makefile ionization/preprocessor/Makefile stella/res/Makefile eos/eosFreeEOS_builder/Makefile eos/eosCMS_builder/mixing.mk eos/eosCMS_builder/resample.mk eos/eosDT_builder/Makefile
