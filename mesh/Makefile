# Every src/<name>.cpp becomes bin/<name>. No dependencies beyond Apple clang.
CXX = clang++
CXXFLAGS = -std=c++20 -O2 -Wall -Wextra
BINS = $(patsubst src/%.cpp,bin/%,$(wildcard src/*.cpp))
all: $(BINS)
bin/%: src/%.cpp $(wildcard src/*.hpp)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<
bin/gentail3d: src/genwb3d.cpp
# About ten seconds: grids with known answers, and damaged ones that must be refused.
test: bin/check bin/plot bin/make_grids bin/gen2d bin/oc2d
	python3 tests/test_check.py
	python3 tests/test_airfoils.py
bin/make_grids: tests/make_grids.cpp src/grid.hpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<
clean:
	rm -rf bin
.PHONY: all test clean
