CXX ?= c++
CXXFLAGS ?= -O3 -g -std=c++20 -Wall -Wextra -Wpedantic
CPPFLAGS += -Isrc
LDLIBS += -ldl
SRC := $(wildcard src/*.cpp)
OBJ := $(SRC:src/%.cpp=out/%.o)
B4OBJ := $(SRC:src/%.cpp=out/bsim/%.o)

OSDIOBJ := $(SRC:src/%.cpp=out/osdi/%.o)
MODELOBJ := $(SRC:src/%.cpp=out/models-build/%.o)
# Prefer inputs prepared by the public recipes. Preserve existing offline setups.
local_or_shared = $(if $(wildcard $(1)),$(1),$(or $(wildcard ../mirch-references/$(2)),$(1)))
NGSOURCE ?= $(call local_or_shared,out/model-sources/ngspice,ngspice)
NGSPICE ?= $(call local_or_shared,out/references/bin/ngspice-47,bin/ngspice-47)
XYCE ?= $(call local_or_shared,out/references/bin/Xyce-7.10.0,bin/Xyce-7.10.0)
.PHONY: all check bsim4 osdi models
all: out/mirch
bsim4: out/mirch-bsim4
osdi: out/mirch-osdi
models: out/mirch-models

# Keep the last complete executable available during a relink.
out/mirch-models: $(MODELOBJ) out/bsim4.a
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -pthread -lm -o $@.tmp
	mv $@.tmp $@
out/models-build/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DMIRCH_OSDI -pthread -DMIRCH_BSIM4 -I"$(NGSOURCE)/src/osdi" -MMD -MP -c $< -o $@
out/mirch-osdi: $(OSDIOBJ)
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -pthread -o $@.tmp
	mv $@.tmp $@
out/osdi/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DMIRCH_OSDI -pthread -I"$(NGSOURCE)/src/osdi" -MMD -MP -c $< -o $@
out/mirch: $(OBJ)
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -o $@.tmp
	mv $@.tmp $@
out/mirch-bsim4: $(B4OBJ) out/bsim4.a
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -pthread -lm -o $@.tmp
	mv $@.tmp $@
out/bsim4.a: models/bsim4/adapter.c models/bsim4/bsim4.h models/bsim4/build.sh models/bsim4/host.h models/bsim4/revision.c models/bsim4/bridge.h
	@test -n "$(NGBUILD)" || { echo 'Set NGBUILD to the configured ngspice 47 root containing src/ and build/.' >&2; exit 1; }
	models/bsim4/build.sh "$(NGBUILD)" $@
out/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@
out/bsim/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -pthread -DMIRCH_BSIM4 -MMD -MP -c $< -o $@

# Keep test drivers incremental and track their own header dependencies.
CHECKS := $(patsubst tests/%/check.cpp,out/check-%,$(wildcard tests/*/check.cpp))
$(CHECKS:out/%=out/drivers/%.o): out/drivers/check-%.o: tests/%/check.cpp
CHECKS += out/check-linear out/check-mesh
out/drivers/check-linear.o: tests/linear/test.cpp
out/drivers/check-mesh.o: tests/linear/mesh.cpp
out/drivers/logic-wallace.o: tests/logic/wallace.cpp
out/drivers/sensitivity.o: bench/gradients/main.cpp
out/drivers/sensitivity.o out/sensitivity: private THREAD_FLAGS = -pthread
DRIVERS := $(CHECKS) out/logic-wallace out/sensitivity
DRIVER_OBJ := $(DRIVERS:out/%=out/drivers/%.o)
$(DRIVER_OBJ):
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(THREAD_FLAGS) -UNDEBUG -MMD -MP -c $< -o $@

# Share the exact CLI objects. Each link extracts only referenced members.
# Recreate the thin archive when sources disappear so old symbols can't linger.
LIB := $(filter-out out/main.o,$(OBJ))
out/testlib.a: $(LIB) src
	$(RM) $@.tmp
	$(AR) crsT $@.tmp $(LIB)
	mv $@.tmp $@
$(DRIVERS): out/%: out/drivers/%.o out/testlib.a
	$(CXX) $(CXXFLAGS) $(THREAD_FLAGS) $(LDFLAGS) $^ $(LDLIBS) -o $@
-include $(DRIVER_OBJ:.o=.d)

# tools/test.py also reads this list for focused CLI checks.
CLI_EXTRA := tests/parser/parallel.py tests/logic/race.py tests/logic/session.py tests/gradients/ac.py
.PHONY: unit cli labs check-bsim4
check: unit cli labs
	@python3 tools/guide.py check
unit: $(CHECKS)
	@set -e; for t in $^; do "$$t"; done
cli: out/mirch
	@python3 tests/check.py $<
	@set -e; for t in tests/*/check.py $(CLI_EXTRA); do python3 "$$t" $<; done
	@python3 bench/cell/check.py --mirch $< --step 10000 --rtol .001 --feed
	@python3 bench/rc/run.py --waveforms --output out/check-rc.jsonl
out/corner: lab/corner/grid.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@
labs: out/mirch out/corner
	@python3 lab/corner/check.py out/corner
	@python3 lab/observability/check.py out/mirch
	@python3 lab/periodic/check.py
	@python3 lab/channel/check.py
	@python3 lab/cascade/check.py > /dev/null
OSDI ?= out/bsimcmg.osdi
.PHONY: check-osdi check-models
out/check-model-cards: tests/model_library/check.cpp $(filter-out out/models-build/main.o,$(MODELOBJ)) out/bsim4.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -UNDEBUG -DMIRCH_OSDI -DMIRCH_BSIM4 $^ $(LDFLAGS) $(LDLIBS) -pthread -lm -o $@
check-models: out/mirch-models out/check-model-cards
	@out/check-model-cards "$(OSDI)"
	@python3 tests/mi_device/models.py $< --osdi "$(OSDI)"
	@python3 tests/gradients/compact.py $< "$(OSDI)" --ngspice "$(NGSPICE)"
	@python3 tests/bias/compact.py $< "$(OSDI)" "$(NGSPICE)"
	@python3 models/mixed/check.py $< "$(OSDI)" "$(NGSPICE)"
	@python3 tests/prebias/compact.py $< "$(OSDI)" "$(NGSPICE)"
out/check-osdi: models/osdi/device.cpp out/osdi/osdi.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -UNDEBUG -DMIRCH_OSDI -pthread -I"$(NGSOURCE)/src/osdi" $^ $(LDFLAGS) $(LDLIBS) -o $@
out/osdi-plan-test: models/osdi/plan_test.cpp out/osdi/osdi.o out/osdi/source.o out/osdi/device.o out/osdi/bipolar.o out/osdi/compiled_plan.o out/osdi/physics_ir.o out/osdi/physics_models.o out/osdi/physics_simd.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -pthread -DMIRCH_OSDI $(LDFLAGS) $^ $(LDLIBS) -o $@
check-osdi: out/mirch-osdi out/check-osdi out/osdi-plan-test
	@out/check-osdi "$(OSDI)"
	@out/osdi-plan-test "$(OSDI)"
	@python3 models/osdi/plan.py $< "$(OSDI)"
	@python3 models/osdi/check.py $< "$(OSDI)" "$(NGSPICE)" "$(XYCE)"
out/bsim-plan-test: models/bsim4/plan_test.cpp out/bsim/bsim.o out/bsim/source.o out/bsim/device.o out/bsim/bipolar.o out/bsim/compiled_plan.o out/bsim/physics_ir.o out/bsim/physics_models.o out/bsim/physics_simd.o out/bsim4.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -pthread -DMIRCH_BSIM4 $(LDFLAGS) $^ $(LDLIBS) -lm -o $@
check-bsim4: out/mirch-bsim4 out/bsim-plan-test
	@out/bsim-plan-test
	@python3 models/bsim4/check.py out/bsim4.a --ngspice "$(NGSPICE)"
	@python3 models/bsim4/circuits.py $< "$(NGSPICE)"
	@python3 models/bsim4/reuse.py $<
	@python3 models/bsim4/plan.py $<
	@python3 tests/parser/bins.py $< --ngspice "$(NGSPICE)"
	@$< tests/transient/bsim.cir >/dev/null

-include $(OBJ:.o=.d) $(B4OBJ:.o=.d) $(OSDIOBJ:.o=.d) $(MODELOBJ:.o=.d)
