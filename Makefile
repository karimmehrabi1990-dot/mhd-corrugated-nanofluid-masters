FC = gfortran
FFLAGS = -O3 -Wall -Wextra

all: build/mhd_triangular_solver

build:
	mkdir -p build results

build/mhd_triangular_solver: fortran/mhd_triangular_solver.f90 | build
	$(FC) $(FFLAGS) $< -o $@

clean:
	rm -rf build/
