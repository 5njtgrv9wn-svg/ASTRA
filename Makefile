# macOS, Apple Silicon. No Python packages needed by the standard path.
.PHONY: all check check-full sample clean les check-les
all:
	$(MAKE) -C mesh
	$(MAKE) -C solver all bin/render
sample:
	tools/grids.sh 1 coarse
	solver/bin/cfd --case cases/naca0012_a10_comp.json --grid grids/naca0012/coarse --out runs/sample --device gpu
check: all
	python3 tools/test_memory.py
	python3 tools/test_walls.py
	python3 tools/test_hex.py
	python3 tools/test_render.py
	python3 tools/test_m6_a606.py
	python3 tools/test_m6_shear.py
	python3 -m model.check_cases
	sh model/tests/run.sh
	$(MAKE) -C mesh test
	tools/grids.sh 1 coarse
	$(MAKE) -C solver check
	python3 solver/tools/test_tools.py
check-full:
	python3 tools/fetch_data.py all
	$(MAKE) check
	$(MAKE) -C solver check-mms-full
les:
	$(MAKE) -C les
check-les:
	$(MAKE) -C les check
clean:
	$(MAKE) -C mesh clean
	$(MAKE) -C solver clean
	$(MAKE) -C les clean
