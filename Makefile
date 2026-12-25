ifeq ($(origin FC),default)
  FC := gfortran
endif
FC      ?= gfortran
OPENMP  ?= 1
DEBUG   ?= 0
NATIVE  ?= 1
BUILDDIR := build

FFLAGS  := -J$(BUILDDIR) -I$(BUILDDIR)
LDFLAGS :=

ifeq ($(DEBUG),1)
  FFLAGS += -O0 -g -Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace
else
  FFLAGS += -O3 -funroll-loops
  ifeq ($(NATIVE),1)
    FFLAGS += -march=native
  endif
endif

ifeq ($(OPENMP),1)
  FFLAGS  += -fopenmp
  LDFLAGS += -fopenmp
endif

.PHONY: all test clean

all: $(BUILDDIR)/convection_solver $(BUILDDIR)/potential_flow $(BUILDDIR)/stokes_convection

$(BUILDDIR):
	@mkdir -p $(BUILDDIR)

$(BUILDDIR)/convection_solver.o: src/convection_solver.f90 | $(BUILDDIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILDDIR)/main.o: src/main.f90 $(BUILDDIR)/convection_solver.o | $(BUILDDIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILDDIR)/convection_solver: $(BUILDDIR)/convection_solver.o $(BUILDDIR)/main.o
	$(FC) $^ -o $@ $(LDFLAGS)

$(BUILDDIR)/potential_flow_main.o: src/potential_flow_main.f90 $(BUILDDIR)/convection_solver.o | $(BUILDDIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILDDIR)/potential_flow: $(BUILDDIR)/convection_solver.o $(BUILDDIR)/potential_flow_main.o
	$(FC) $^ -o $@ $(LDFLAGS)

$(BUILDDIR)/stokes_convection_main.o: src/stokes_convection_main.f90 $(BUILDDIR)/convection_solver.o | $(BUILDDIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILDDIR)/stokes_convection: $(BUILDDIR)/convection_solver.o $(BUILDDIR)/stokes_convection_main.o
	$(FC) $^ -o $@ $(LDFLAGS)

$(BUILDDIR)/test_poisson_mms.o: tests/test_poisson_mms.f90 $(BUILDDIR)/convection_solver.o | $(BUILDDIR)
	$(FC) $(FFLAGS) -c $< -o $@

$(BUILDDIR)/test_poisson_mms: $(BUILDDIR)/convection_solver.o $(BUILDDIR)/test_poisson_mms.o
	$(FC) $^ -o $@ $(LDFLAGS)

test: $(BUILDDIR)/test_poisson_mms
	$(abspath $(BUILDDIR)/test_poisson_mms)

clean:
	rm -rf $(BUILDDIR) *.dat *.gif mms_convergence.png dynamic_data/*.dat dynamic_data/*.gif
