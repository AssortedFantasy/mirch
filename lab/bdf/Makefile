# Run from the checkout root with the same configuration as out/mirch-models.
include Makefile

out/bdf: lab/bdf/main.cpp $(filter-out out/models-build/main.o,$(MODELOBJ)) out/bsim4.a out/.link
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DMIRCH_OSDI -DMIRCH_BSIM4 -pthread \
	    $(filter %.cpp %.o %.a,$^) $(LDFLAGS) $(LDLIBS) -lm -o $@.tmp
	mv $@.tmp $@
