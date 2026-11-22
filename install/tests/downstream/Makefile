# Downstream Makefile consumer of an installed MOAB (driven by check_downstream.sh).
#   make consumer    MOAB_MAKE=<prefix>/lib/moab.make   flags and libraries from moab.make
#   make consumer-pc MOAB_MAKE=<prefix>/lib/moab.make   flags and libraries from pkg-config MOAB;
#                    moab.make only supplies the compiler (MPI wrappers for a parallel MOAB)
MOAB_MAKE ?= $(error set MOAB_MAKE=<prefix>/lib/moab.make)
include $(MOAB_MAKE)

.PHONY: all clean
all: consumer

consumer: consumer.cpp
	$(MOAB_CXX) $(MOAB_CXXFLAGS) $(MOAB_CPPFLAGS) $(MOAB_INCLUDES) -o $@ $< $(MOAB_LIBS_LINK)

consumer-pc: consumer.cpp
	$(MOAB_CXX) $(MOAB_CXXFLAGS) $$(pkg-config --cflags MOAB) -o $@ $< $$(pkg-config --libs MOAB)

clean:
	rm -f consumer consumer-pc
