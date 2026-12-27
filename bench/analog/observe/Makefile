# make -f Makefile -f bench/analog/observe/Makefile out/trajectory
out/trajectory: bench/analog/observe/trajectory.cpp src/logic/arc.hpp src/logic/events.hpp $(LIB)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LIB) $(LDFLAGS) $(LDLIBS) -o $@
