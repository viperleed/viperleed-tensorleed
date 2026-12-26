# Build the TensErLEED programs ref-calc and rfactor.
#
#   make [all|refcalc|rfactor|debug|clean] [FC=...]
#        [FFLAGS=...] [BLAS=...] [LDLIBS=...] [BUILDDIR=...] [BINDIR=...]
#        [PROGRAMS=...]
#   make print-<VARIABLE>     print the value of a variable, e.g. REFCALC_SOURCES
#
# ref-calc takes its array sizes from its input (FIN): one build serves every
# input, whatever its LMAX.
#
# BLAS are the BLAS/LAPACK link flags (default: system BLAS and LAPACK;
# e.g. BLAS=-lopenblas); LDLIBS, all libraries ref-calc links (default:
# BLAS). rfactor uses neither BLAS nor LAPACK and links no libraries.
#
# The executables BINDIR/ref-calc and BINDIR/rfactor go to bin/; objects and
# module files go to BUILDDIR (build/). Nothing else in the source tree is
# written. BINDIR does not follow BUILDDIR: set both to build elsewhere.
# A build with other FFLAGS (also with BUILDDIR set alone) therefore puts its
# executables in bin/ too, and a plain make afterwards does not rebuild them:
# get the default build back with make clean followed by make, or with make -B.
# 'debug' builds PROGRAMS (default: both, of 'refcalc' and 'rfactor') with
# DEBUG_FFLAGS, objects and executables in BUILDDIR/debug, e.g.
# make debug PROGRAMS=rfactor
#
# Each program's free-form sources (REFCALC_F90, RFACTOR_F90) are listed in
# dependency order, modules first, and compile in that order with
# -std=f2018; their objects go to BUILDDIR/obj/<program> and their module
# files to BUILDDIR/mod/<program>, so modules of the same name in the two
# programs do not clash.
# <PROGRAM>_SOURCES lists all sources of a program.

FC = gfortran
FFLAGS = -O2
BLAS = -llapack -lpthread -lblas
LDLIBS = $(BLAS)
BUILDDIR = build
BINDIR = bin
DEBUG_FFLAGS = -O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall
STD_FFLAGS = -std=f2018

B := $(BUILDDIR)

REFCALC_F90 = lib/kinds.f90 lib/constants.f90 lib/leed_types.f90 \
              lib/leed_output.f90 lib/angular_coefficients.f90 \
              lib/atomic_scattering.f90 lib/beam_selection.f90 \
              lib/bravais_layer.f90 lib/composite_layer.f90 \
              lib/layer_stacking.f90 lib/surface_amplitudes.f90 \
              lib/leed_input.f90 src/refcalc.f90
REFCALC_SOURCES = $(REFCALC_F90)
RFACTOR_F90 = lib/rfacsb.f90 src/rfactor.f90
RFACTOR_SOURCES = $(RFACTOR_F90)

vpath %.f90 lib src

# objects of the free-form sources $(2) of program $(1)
f90_objects = $(patsubst %.f90,$(B)/obj/$(1)/%.o,$(notdir $(2)))
REFCALC_F90_OBJ := $(call f90_objects,refcalc,$(REFCALC_F90))
RFACTOR_F90_OBJ := $(call f90_objects,rfactor,$(RFACTOR_F90))

# each free-form object depends on the one listed before it
chain = $(if $(word 2,$(1)),$(eval $(word 2,$(1)): $(firstword $(1)))$(call chain,$(wordlist 2,$(words $(1)),$(1))))
$(call chain,$(REFCALC_F90_OBJ))
$(call chain,$(RFACTOR_F90_OBJ))

.PHONY: all refcalc rfactor debug clean

PROGRAMS = refcalc rfactor
# else the first rule of the dependency chain above would be the default
.DEFAULT_GOAL := all

all: $(PROGRAMS)

refcalc: $(BINDIR)/ref-calc

rfactor: $(BINDIR)/rfactor

debug:
	$(MAKE) $(PROGRAMS) FFLAGS='$(DEBUG_FFLAGS)' BUILDDIR='$(BUILDDIR)/debug' \
		BINDIR='$(BUILDDIR)/debug'

print-%:
	@echo '$($*)'

$(sort $(BINDIR) $(B)/obj/refcalc $(B)/obj/rfactor $(B)/mod/refcalc $(B)/mod/rfactor):
	mkdir -p $@

$(B)/obj/refcalc/%.o: %.f90 | $(B)/obj/refcalc $(B)/mod/refcalc
	$(FC) $(FFLAGS) $(STD_FFLAGS) -J$(B)/mod/refcalc -o $@ -c $<

$(B)/obj/rfactor/%.o: %.f90 | $(B)/obj/rfactor $(B)/mod/rfactor
	$(FC) $(FFLAGS) $(STD_FFLAGS) -J$(B)/mod/rfactor -o $@ -c $<

# ref-calc
$(BINDIR)/ref-calc: $(REFCALC_F90_OBJ) | $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $^ $(LDLIBS)

# rfactor
$(BINDIR)/rfactor: $(RFACTOR_F90_OBJ) | $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $^

clean:
	rm -f $(BINDIR)/ref-calc $(BINDIR)/rfactor \
	      $(B)/obj/*/*.o $(B)/mod/*/*.mod
	rm -f $(B)/debug/ref-calc $(B)/debug/rfactor \
	      $(B)/debug/obj/*/*.o $(B)/debug/mod/*/*.mod
