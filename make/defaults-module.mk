# Reset parameters
EXTRACT_DATA_COMMANDS :=
MODULE_NAME :=
SRCS :=
SRCS_GENERATED :=
INTERNAL_DEPENDS_ON :=
EXTERNAL_DEPENDS_ON :=
BINTYPE :=
LIB_NAMES :=
MANUAL_LIB :=
MODULE_PROFILE :=
INCLUDE_DIRS := public private
EXEC_NAME :=

SRCS_CHECK :=
CHECK_RESULTS_GOLDEN :=
CHECK_DIFF_PROG := diff -b
# Can be disabled by setting CHECK_FILTER_PROG = cat
CHECK_FILTER_PROG := grep -Ev "^(write)|(create rate data for)|( read )|( write )|(                           number not already in cache:)"

MODULES :=
INSTALL_INCLUDES :=
INSTALL_COMMANDS :=

MODULE_PATH := $(dir $(word $(words ${MAKEFILE_LIST}),1st ${MAKEFILE_LIST}))
MODULE_PATH := $(MODULE_PATH:/=)
MODULE_MAKEFILE := $(notdir $(word $(words ${MAKEFILE_LIST}),1st ${MAKEFILE_LIST}))
