# GNU Make 3.81. `make` builds bin/cfd, `make check` runs all tests.
CXX := clang++
COMMIT := $(shell git -C .. rev-parse --short HEAD 2>/dev/null || echo unknown)
CXXFLAGS := -std=c++20 -O3 -mcpu=native -ffp-contract=on -Wall -Wextra -MMD -MP
CORE := mesh solver run
CORE_OBJ := $(CORE:%=build/%.o)

.PHONY: all check clean
all: bin/cfd
bin/cfd: build/main.o build/device.o build/gpu.o $(CORE_OBJ)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $(filter %.cpp %.o,$^) -framework Foundation -framework Metal
build/device.o: metal/device.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c -o $@ $<
build/%.o: core/%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c -o $@ $<
# The commit is stamped into status.json; rebuild run.o when it changes.
build/commit: FORCE
	@mkdir -p build; echo $(COMMIT) | cmp -s - $@ || echo $(COMMIT) > $@
FORCE:
build/run.o: build/commit
build/run.o: CXXFLAGS += -DCFD_COMMIT='"$(COMMIT)"'
check: all
clean:
	rm -rf build bin
-include $(wildcard build/*.d)
# Each part adds its own tests with "check: name" rules.
-include $(wildcard verify/*.mk)
