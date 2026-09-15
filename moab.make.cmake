# Makefile fragment describing how to compile and link against MOAB:
#   include /path/to/moab.make
#   app: app.cpp
#   	$(MOAB_CXX) $(MOAB_CXXFLAGS) $(MOAB_CPPFLAGS) $(MOAB_INCLUDES) -o $@ $< $(MOAB_LIBS_LINK)

# Feature list (yes/no, as in the autotools-generated moab.make)
MOAB_MPI_ENABLED = @MOAB_MAKE_MPI_ENABLED@
MOAB_FORTRAN_ENABLED = @MOAB_MAKE_FORTRAN_ENABLED@
# The iTAPS/iMesh bindings are not part of this source tree - there is no
# itaps/ directory and no --enable-imesh - so this is fixed at "no" rather than
# substituted.  It still has to be *defined*: examples/fortran/makefile tests
# it, and against an undefined variable that test silently compared against the
# empty string.  Substitute it properly if iMesh support ever returns.
MOAB_IMESH_ENABLED = no
MOAB_HDF5_ENABLED = @MOAB_MAKE_HDF5_ENABLED@
MOAB_NETCDF_ENABLED = @MOAB_MAKE_NETCDF_ENABLED@
MOAB_PNETCDF_ENABLED = @MOAB_MAKE_PNETCDF_ENABLED@
MOAB_TEMPESTREMAP_ENABLED = @MOAB_MAKE_TEMPESTREMAP_ENABLED@
MOAB_METIS_ENABLED = @MOAB_MAKE_METIS_ENABLED@
MOAB_PARMETIS_ENABLED = @MOAB_MAKE_PARMETIS_ENABLED@
MOAB_ZOLTAN_ENABLED = @MOAB_MAKE_ZOLTAN_ENABLED@
MOAB_EIGEN3_ENABLED = @MOAB_MAKE_EIGEN3_ENABLED@

# Library and include paths. This file is generated twice: the copy in the
# build tree points at the build/source trees, the installed copy at the
# install prefix.
MOAB_LIBDIR = @MOAB_MAKE_LIBDIR@
# Include dirs and compile definitions of the TPLs MOAB was built with; their
# headers are reached through MOAB's own public headers.
MOAB_TPL_INCLUDES = @MOAB_TPL_INCLUDE_FLAGS@
MOAB_INCLUDES = @MOAB_MAKE_INCLUDES@ $(MOAB_TPL_INCLUDES)

MOAB_CPPFLAGS = @CPPFLAGS@
MOAB_CXXFLAGS = @CXXFLAGS@
MOAB_CFLAGS = @CFLAGS@
MOAB_FFLAGS = @FFLAGS@
MOAB_FCFLAGS = @FFLAGS@
MOAB_LDFLAGS = @EXPORT_LDFLAGS@ @CXX_LDFLAGS@ @LDFLAGS@

# Libraries MOAB depends on (absolute paths and -l flags)
MOAB_EXT_LIBS = @MOAB_TPL_LINK_FLAGS@
# A shared libMOAB is found at run time through an rpath to MOAB_LIBDIR (as a
# CMake consumer gets automatically); empty for a static libMOAB.
MOAB_RPATH = @MOAB_MAKE_RPATH@
# The C++ runtime, for the Fortran examples: libMOAB is C++ but they are linked
# by the Fortran driver, which does not pull it in on its own.
MOAB_CXX_RUNTIME_LIBS = @MOAB_MAKE_CXX_RUNTIME@
# MPI's Fortran bindings, likewise: MOAB_EXT_LIBS carries the C/C++ MPI libraries
# only, and those do not define the mpi_*_ symbols an F90 unit references.
MOAB_FC_MPI_LIBS = @MOAB_MAKE_FC_MPI_LIBS@
MOAB_LIBS_LINK = ${MOAB_LDFLAGS} -L${MOAB_LIBDIR} $(MOAB_RPATH) -lMOAB $(MOAB_EXT_LIBS)
DAGMC_LIBS_LINK = ${MOAB_LDFLAGS} -L${MOAB_LIBDIR} $(MOAB_RPATH) @DAGMC_LIBS@ -lMOAB $(MOAB_EXT_LIBS)

MOAB_CXX = @CXX@
MOAB_CC  = @CC@
MOAB_FC  = @FC@
MOAB_F77  = @F77@
