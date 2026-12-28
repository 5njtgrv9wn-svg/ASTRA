# Order of accuracy with a manufactured solution. Included by the solver Makefile.
#   make check-mms         judged sets        make check-mms-full    all sets, writes build/mms_full.json
build/test_mms.o: verify/test_mms.cpp verify/mms_generated.h
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c -o $@ $<
bin/test_mms: build/test_mms.o build/mesh.o build/solver.o
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $^
.PHONY: check-mms check-mms-full
# Not part of "make check": it takes about 10 minutes and needs runs/.lock.
check-mms: bin/test_mms
	bin/test_mms --json build/mms.json
check-mms-full: bin/test_mms
	bin/test_mms --full --json build/mms_full.json
