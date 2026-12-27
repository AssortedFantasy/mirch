# make -f Makefile -f bench/analog/observe/Makefile out/trajectory
out/trajectory: bench/analog/observe/trajectory.cpp bench/analog/observe/Makefile $(LIB) out/.link
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) $< $(LIB) $(LDFLAGS) $(LDLIBS) -o $@
-include out/trajectory.single.d
