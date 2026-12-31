# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(if $(wildcard $(HOME)/workspace/WaterWaveLab/WaterWaveDocs/build.jl),$(abspath $(HOME)/workspace/WaterWaveLab/WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs)))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(CURDIR)/test:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-el-fitting tutorial-sgn-m3beta-bores tutorial-nonconvex-capillary tutorial-averaged-lagrangian tutorial-soliton-dsw-tunneling models-dispersion integrable-whitham el-dsw-fitting nonconvex-dsw averaged-lagrangian phenomena-bridges
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures test
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_el_fitting.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_sgn_m3beta_bores.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_nonconvex_capillary.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_averaged_lagrangian.jl
	$(JULIA) --startup-file=no -O0 --project=test docs/examples/tut_soliton_dsw_tunneling.jl
measure:
	$(JULIA) --startup-file=no --project=test docs/measure.jl
	$(JULIA) --startup-file=no --project=test docs/measure_tutorials.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/draw_tutorials.py
test:
	$(JULIA) --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include(joinpath(pwd(), "test", "runtests.jl"))'
