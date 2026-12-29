# Tests of core/. Included by the solver Makefile; `make check-core` runs only these.
CORE_TESTS := reader geometry solver run
.PHONY: check-core
check: check-core check-physics
check-core: bin/cfd $(CORE_TESTS:%=build/test_core_%)
	@set -e; for t in $(CORE_TESTS); do build/test_core_$$t build/$${t}_test; done
build/test_core_%: verify/test_core_%.cpp build/mesh.o build/solver.o
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp %.o,$^)
bin/test_shock: verify/test_shock.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<
.PHONY: check-shock
check: check-shock
check-shock: bin/test_shock
	bin/test_shock build/shock_tube.csv
bin/render: tools/render.cpp core/json.h
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $< -lz
