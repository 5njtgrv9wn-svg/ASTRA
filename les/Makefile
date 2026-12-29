# Optional unsteady solver. The existing ASTRA steady build has no NumPy dependency.
PYTHON ?= python3
THREADS ?= 1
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

.PHONY: all check sample study outlet verify clean help
all: build/libastra_les.so
build/libastra_les.so: flow.cpp lattice.h radiation.h $(DEPS) Makefile
	@mkdir -p build
	$(CXX) $(FLAGS) $(CXXFLAGS) flow.cpp -o $@
check: all
	$(PYTHON) -m unittest -v test_les
sample: all
	$(PYTHON) taylor_green.py --cells 32 --threads $(THREADS) --out "$(OUT)/tgv32"
outlet: all
	$(PYTHON) outlet_study.py --out "$(OUT)/outlet"
study: all
	$(PYTHON) analytic.py --out "$(OUT)/analytic"
	$(PYTHON) taylor_green.py --cells 64 --threads $(THREADS) --out "$(OUT)/tgv64"
	$(PYTHON) cylinder.py --cells 16 --threads $(THREADS) --out "$(OUT)/cylinder16"
verify: check
	$(PYTHON) -c 'import matplotlib.pyplot'
	$(PYTHON) analytic.py --out "$(OUT)/analytic"
	$(PYTHON) outlet_study.py --out "$(OUT)/outlet"
	$(PYTHON) taylor_green.py --cells 32 --threads 1 --out "$(OUT)/tgv32"
	$(PYTHON) taylor_green.py --cells 64 --threads $(THREADS) --out "$(OUT)/tgv64"
	$(PYTHON) taylor_green.py --cells 128 --threads $(THREADS) --out "$(OUT)/tgv128"
	$(PYTHON) cylinder.py --cells 16 --threads $(THREADS) --out "$(OUT)/cylinder16"
	$(PYTHON) cylinder.py --cells 24 --threads $(THREADS) --out "$(OUT)/cylinder24"
	$(PYTHON) cylinder.py --cells 32 --threads $(THREADS) --out "$(OUT)/cylinder32"
	$(PYTHON) cylinder.py --cells 24 --upstream 25 --downstream 25 --height 50 \
	    --threads $(THREADS) --out "$(OUT)/wide24"
	$(PYTHON) validation_report.py --tgv "$(OUT)/tgv32" "$(OUT)/tgv64" "$(OUT)/tgv128" \
	    --cylinder "$(OUT)/cylinder16" "$(OUT)/cylinder24" "$(OUT)/cylinder32" "$(OUT)/wide24" \
	    --outlet "$(OUT)/outlet" \
	    --out "$(OUT)/report"
help:
	@echo "make -C les                    Build the C++20 engine"
	@echo "make -C les check              Low-cost math, coupling, restart and continuum tests"
	@echo "make -C les sample             32^3 Taylor-Green LES to ten convective times"
	@echo "make -C les outlet             Acoustic, gust and vortex outlet comparisons"
	@echo "make -C les study              Analytical refinement, 64^3 LES and Re 100 cylinder"
	@echo "make -C les verify             Full published studies and report, needs Matplotlib"
	@echo "Set PYTHON=python3 with NumPy installed, THREADS=1 and OUT=../runs/les as needed."
	@echo "Choose a new output path for each repeat. The study can take several minutes."
clean:
	rm -rf build
