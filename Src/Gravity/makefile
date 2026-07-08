# ----------------------------------------------------------------------
# Included makefile for Gravity module
# ----------------------------------------------------------------------

VPATH        += $(SRC)/Gravity
INCLUDE_DIRS += -I$(SRC)/Gravity

OBJ += 	gravity_utils.o \
	mg_grid.o \
	lp.o \
	multipole.o \
	poisson_solvers.o\
	rkl_utils.o\
	mpi_utils.o\
	mg_utils_common.o\
	singlegrid.o\
	sg_boundary.o\
	solve_poisson.o\
	acceleration.o\

HEADERS += gravity.h

include $(SRC)/Gravity/Cartesian/makefile

