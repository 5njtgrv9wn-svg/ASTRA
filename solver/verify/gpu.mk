# GPU solver: embedded kernels, tests, timing program. Included by the solver Makefile.
GPU_SRC := physics/types.h physics/blocktri.h physics/flux.h physics/reconstruct.h physics/schemes.h physics/viscous.h physics/sst.h physics/sa.h \
           core/point.h metal/shared.h metal/kernels.metal
GPU_LINK := -framework Foundation -framework Metal

# All kernel source as one C++ string literal; local includes are dropped because the files are joined.
build/kernels.inc: $(GPU_SRC) verify/gpu.mk
	@mkdir -p build
	@{ echo 'R"MSL('; sed -e '/^#include "/d' -e '/^#pragma once/d' $(GPU_SRC); echo ')MSL"'; } > $@
build/gpu.o: metal/gpu.mm build/kernels.inc
	$(CXX) $(CXXFLAGS) -fobjc-arc -Ibuild -c -o $@ $<
build/%.o: verify/%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c -o $@ $<
bin/test_gpu: build/test_gpu.o build/gpu.o build/mesh.o build/solver.o
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^ $(GPU_LINK)
bin/bench: build/bench.o build/gpu.o build/mesh.o build/solver.o
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^ $(GPU_LINK)
.PHONY: check-gpu
check: check-gpu
check-gpu: bin/test_gpu
	bin/test_gpu
