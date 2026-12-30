# Optional unsteady solver. The existing ASTRA steady build has no NumPy dependency.
PYTHON ?= python3
THREADS ?= 1
COLLISION ?= regularized
OUT ?= ../runs/les
FLAGS := -std=c++20 -O3 -ffp-contract=on -fno-math-errno -fPIC -Wall -Wextra
DEPS := ../solver/physics/types.h
ifeq ($(shell uname -s),Darwin)
CXX := clang++
FLAGS += -fblocks -dynamiclib
ifeq ($(shell uname -m),arm64)
FLAGS += -mcpu=native
endif
DEPS += ../solver/core/parallel.h
else
FLAGS += -pthread -shared
endif

.PHONY: all check check-refinement refinement sample study outlet stability surface cavity verify clean help
all: build/libastra_les.so
build/libastra_les.so: flow.cpp lattice.h wale.h radiation.h skin.h surface.h refinement.h reflux.h trace.h $(DEPS) Makefile
	@mkdir -p build
	$(CXX) $(FLAGS) $(CXXFLAGS) flow.cpp -o $@
check: all
	$(PYTHON) -m unittest -v test_les test_surface test_cavity test_wale test_wale_modes test_hrr
check-refinement: all
	$(PYTHON) -m unittest -v test_refinement
refinement: check-refinement
	$(PYTHON) -c 'import matplotlib.pyplot'
	@for item in pulse shear vortex corner wake; do \
	  for n in 1 2; do \
	    $(PYTHON) refinement_study.py $$item --scale $$n --threads $(THREADS) --out "$(OUT)/refinement" || exit 1; \
	  done; \
	done
	$(PYTHON) refinement_study.py noise --threads $(THREADS) --out "$(OUT)/refinement"
	@for grid in uniform refined; do \
	  $(PYTHON) refinement_study.py heave --grid $$grid --threads $(THREADS) --out "$(OUT)/refinement" || exit 1; \
	done
	@for n in 16 32 64; do \
	  $(PYTHON) refinement_gust.py --cells $$n --threads $(THREADS) --out "$(OUT)/refinement" || exit 1; \
	done
	$(PYTHON) refinement_gust.py --boundary open --threads $(THREADS) --out "$(OUT)/refinement"
	$(PYTHON) refinement_gust.py --corners --threads $(THREADS) --out "$(OUT)/refinement"
	$(PYTHON) refinement_study.py report --out "$(OUT)/refinement"
	$(PYTHON) refinement_symbol.py --out "$(OUT)/refinement"
sample: all
	$(PYTHON) taylor_green.py --collision $(COLLISION) --cells 32 --threads $(THREADS) --out "$(OUT)/tgv32"
outlet: all
	$(PYTHON) outlet_study.py --collision $(COLLISION) --out "$(OUT)/outlet"
stability: all
	$(PYTHON) stability_study.py --out "$(OUT)/stability"
cavity: all
	@mkdir -p "$(OUT)"
	$(PYTHON) cavity_study.py --threads $(THREADS) --out "$(OUT)/cavity.json"
	$(PYTHON) sphere_wave.py --threads $(THREADS) --out "$(OUT)/sphere.json"

surface: all
	$(PYTHON) -c 'import matplotlib.pyplot'
	$(PYTHON) surface_study.py analytic --out "$(OUT)/surface"
	$(PYTHON) surface_study.py transverse --out "$(OUT)/surface"
	@for n in 8 12 16 24 32; do \
	  $(PYTHON) surface_study.py cylinder --cells $$n --threads $(THREADS) --out "$(OUT)/surface" || exit 1; \
	done
	$(PYTHON) surface_study.py still --threads $(THREADS) --out "$(OUT)/surface"
	$(PYTHON) surface_study.py heave --threads $(THREADS) --out "$(OUT)/surface"
	$(PYTHON) surface_study.py report --out "$(OUT)/surface"
study: all
	$(PYTHON) analytic.py --collision $(COLLISION) --out "$(OUT)/analytic"
	$(PYTHON) taylor_green.py --collision $(COLLISION) --cells 64 --threads $(THREADS) --out "$(OUT)/tgv64"
	$(PYTHON) cylinder.py --collision $(COLLISION) --cells 16 --threads $(THREADS) --out "$(OUT)/cylinder16"
verify: check
	$(PYTHON) -c 'import matplotlib.pyplot'
	$(PYTHON) stability_study.py --plot --out "$(OUT)/stability"
	$(PYTHON) analytic.py --collision $(COLLISION) --out "$(OUT)/analytic"
	$(PYTHON) outlet_study.py --collision $(COLLISION) --out "$(OUT)/outlet"
	$(PYTHON) taylor_green.py --collision $(COLLISION) --cells 32 --threads 1 --out "$(OUT)/tgv32"
	$(PYTHON) taylor_green.py --collision $(COLLISION) --cells 64 --threads $(THREADS) --out "$(OUT)/tgv64"
	$(PYTHON) taylor_green.py --collision $(COLLISION) --cells 128 --threads $(THREADS) --out "$(OUT)/tgv128"
	$(PYTHON) cylinder.py --collision $(COLLISION) --cells 16 --threads $(THREADS) --out "$(OUT)/cylinder16"
	$(PYTHON) cylinder.py --collision $(COLLISION) --cells 24 --threads $(THREADS) --out "$(OUT)/cylinder24"
	$(PYTHON) cylinder.py --collision $(COLLISION) --cells 32 --threads $(THREADS) --out "$(OUT)/cylinder32"
	$(PYTHON) cylinder.py --collision $(COLLISION) --cells 24 --upstream 25 --downstream 25 --height 50 \
	    --threads $(THREADS) --out "$(OUT)/wide24"
	$(PYTHON) validation_report.py --collision $(COLLISION) --tgv "$(OUT)/tgv32" "$(OUT)/tgv64" "$(OUT)/tgv128" \
	    --cylinder "$(OUT)/cylinder16" "$(OUT)/cylinder24" "$(OUT)/cylinder32" "$(OUT)/wide24" \
	    --outlet "$(OUT)/outlet" \
	    --out "$(OUT)/report"
help:
	@echo "make -C les                    Build the C++20 engine"
	@echo "make -C les check              Low-cost math, coupling, restart and continuum tests"
	@echo "make -C les check-refinement   Test the optional two-rate box and coupling transactions"
	@echo "make -C les refinement         Compare refinement to uniform fine, needs Matplotlib"
	@echo "make -C les sample             32^3 Taylor-Green LES to ten convective times"
	@echo "make -C les outlet             Acoustic, gust and vortex outlet comparisons"
	@echo "make -C les stability          Compare collision models in periodic and gust cases"
	@echo "make -C les cavity             Sealed 3-D flow, moving volume and viscous decay"
	@echo "make -C les surface            Sharp walls, moving cylinder and prescribed wing heave"
	@echo "make -C les study              Analytical refinement, 64^3 LES and Re 100 cylinder"
	@echo "make -C les verify             Diffuse-wall and free-flow studies, needs Matplotlib"
	@echo "Set PYTHON=python3 with NumPy installed, THREADS=1 and OUT=../runs/les as needed."
	@echo "COLLISION=regularized or recursive selects the study model. Stability compares both."
	@echo "Surface uses recursive collision. The surface and verify reports need Matplotlib."
	@echo "Choose a new output path for each repeat. The study can take several minutes."
clean:
	rm -rf build
