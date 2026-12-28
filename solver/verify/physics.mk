# Tests of physics/. Include from the solver Makefile, or run alone from solver/:
#   make -f verify/physics.mk check-physics
# Set BUILD to the build folder. No fast-math here: it breaks the NaN checks.
BUILD ?= build
PHYSICS_CXX ?= clang++
PHYSICS_FLAGS ?= -std=c++20 -O2 -Wall -Wextra
PHYSICS_HDR := $(wildcard physics/*.h) verify/physics_cases.h verify/physics_inputs.h

.PHONY: check-physics
check-physics: $(BUILD)/test_physics $(BUILD)/test_physics_metal
	$(BUILD)/test_physics
	$(BUILD)/test_physics_metal .

$(BUILD)/test_physics: verify/test_physics.cpp $(PHYSICS_HDR)
	@mkdir -p $(BUILD)
	$(PHYSICS_CXX) $(PHYSICS_FLAGS) $< -o $@

$(BUILD)/test_physics_metal: verify/test_physics_metal.mm $(PHYSICS_HDR)
	@mkdir -p $(BUILD)
	$(PHYSICS_CXX) $(PHYSICS_FLAGS) -fobjc-arc $< -framework Foundation -framework Metal -o $@
