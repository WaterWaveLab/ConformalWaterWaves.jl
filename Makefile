# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-steep-waves tutorial-bathymetry tutorial-forcing-fields tutorial-precision-operators flat-euler overturning bathymetry dyachenko faraday-ehd kinematics operators balances problems reference
.NOTPARALLEL:
.PHONY: docs check tutorials figures measure test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_steep_waves.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_bathymetry.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_forcing_fields.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_precision_operators.jl
measure:
	$(JULIA) --startup-file=no --project=. docs/measure_waves.jl
	$(JULIA) --startup-file=no --project=. docs/measure_bathymetry.jl
	$(JULIA) --startup-file=no --project=. docs/measure_fields.jl
	$(JULIA) --startup-file=no --project=test docs/measure_benchmarks.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl "$(PYTHON)"
test:
	$(JULIA) --startup-file=no --project=test test/runtests.jl
