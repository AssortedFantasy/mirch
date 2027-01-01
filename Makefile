CXX ?= c++
# Darwin ships shasum and an archiver without thin-archive support.
SHA256 := $(if $(shell command -v sha256sum),sha256sum,shasum -a 256)
HOST_OS := $(shell uname -s)
ARCHIVE_FLAGS := $(if $(filter Darwin,$(HOST_OS)),crs,crsT)
# Explicit compilers may already be wrappers. Cache only default object builds.
# Keep the actual compiler in the build stamps and use it directly for linking.
CCACHE ?= $(shell command -v ccache >/dev/null 2>&1 && echo ccache)
CXX_CACHE := $(if $(filter default,$(origin CXX)),$(CCACHE))
CC_CACHE := $(if $(filter default,$(origin CC)),$(CCACHE))
# Match the Apple Silicon setup recipe on subsequent plain gmake runs.
# Let an explicit environment or command-line compiler win.
ifeq ($(HOST_OS),Darwin)
ifeq ($(origin CXX),default)
CXX := g++-15
endif
ifeq ($(origin CC),default)
export CC := gcc-15
endif
endif
# Keep expression rounding consistent across scalar, prepared and vector
# paths even with native FMA enabled. Explicit std::fma stays fused.
WARN := -std=c++20 -ffp-contract=off -Wall -Wextra -Wpedantic
PROFILE := $(if $(filter undefined,$(origin CXXFLAGS)),release,custom)
DEV_PROFILE := $(if $(filter undefined,$(origin DEVFLAGS)),dev,custom)
# Keep ordinary function symbols. Opt in to source and variable information.
DEBUG ?= 0
ifeq ($(DEBUG),1)
DEBUG_FLAG := -g
else ifeq ($(DEBUG),0)
DEBUG_FLAG := -g0
else
$(error DEBUG must be 0 or 1)
endif
CXXFLAGS ?= -O3 $(DEBUG_FLAG) $(WARN)
DEVFLAGS ?= -O1 $(DEBUG_FLAG) $(WARN)
override CPPFLAGS += -Isrc
LDLIBS += -ldl
ifneq ($(V),1)
.SILENT:
endif
.DELETE_ON_ERROR:
# All compilation rules are explicit. Skip hundreds of implicit suffix searches.
.SUFFIXES:

SRC := $(wildcard src/*.cpp)
OBJ := $(SRC:src/%.cpp=out/%.o)
DEVOBJ := $(SRC:src/%.cpp=out/dev/%.o)
B4OBJ := $(SRC:src/%.cpp=out/bsim/%.o)
OSDIOBJ := $(SRC:src/%.cpp=out/osdi/%.o)
MODELOBJ := $(SRC:src/%.cpp=out/models-build/%.o)

# Prefer inputs prepared by the public recipes. Preserve existing offline setups.
local_or_shared = $(if $(wildcard $(1)),$(1),$(or $(wildcard ../mirch-references/$(2)),$(1)))
NGBUILD ?= $(if $(wildcard out/models/ng/build/src/include/ngspice/config.h),out/models/ng)
NGSOURCE ?= $(if $(wildcard out/models/ng/src/osdi/osdi.h),out/models/ng,$(call local_or_shared,out/model-sources/ngspice,ngspice))
NGSPICE ?= $(call local_or_shared,out/references/bin/ngspice-47,bin/ngspice-47)
XYCE ?= $(call local_or_shared,out/references/bin/Xyce-7.10.0,bin/Xyce-7.10.0)
.PHONY: all dev check bsim4 osdi models
all: out/mirch
dev: out/mirch-dev
bsim4: out/mirch-bsim4
osdi: out/mirch-osdi
models: out/mirch-models

# Compare the current settings with the last build, even on A -> B -> A.
# No parse-time writes. A matching stamp stays untouched, including under -n.
.PHONY: FORCE
define stamp
$(1): $(if $(filter $(2),$(file <$(1))),,FORCE)
	@mkdir -p $$(@D)
	@printf '%s\n' '$(2)' > $$@.tmp && mv $$@.tmp $$@
endef
quote = '$(subst ','"'"',$(1))'
digest = $(or $(firstword $(shell printf '%s' $(call quote,$(1)) | $(SHA256))),$(error Cannot hash build settings with $(SHA256)))
# Record command, resolved tool and version, including local compiler wrappers.
executable = $(1) $(shell path=$$(command -v $(call quote,$(firstword $(1)))) && $(SHA256) "$$path")
tool = $(call executable,$(1)) $(shell $(1) --version)
RULES := $(firstword $(shell $(SHA256) Makefile))
COMPILER := $(RULES) $(call tool,$(CXX)) CPPFLAGS=$(CPPFLAGS) CPATH=$(CPATH) CPLUS_INCLUDE_PATH=$(CPLUS_INCLUDE_PATH)
RELEASE_ID := $(call digest,$(COMPILER) $(PROFILE) CXXFLAGS=$(CXXFLAGS))
DEV_ID := $(call digest,$(COMPILER) $(DEV_PROFILE) DEVFLAGS=$(DEVFLAGS))
# Apple's ar prints its usage when passed --version. Its executable
# digest still invalidates the archive if the tool changes.
ARCHIVER := $(if $(filter Darwin,$(HOST_OS)),$(call executable,$(AR)),$(call tool,$(AR)))
$(eval $(call stamp,out/.compile,$(RELEASE_ID)))
$(eval $(call stamp,out/dev/.compile,$(DEV_ID)))
$(eval $(call stamp,out/.archive,$(call digest,$(ARCHIVER) $(SRC))))
$(eval $(call stamp,out/.link,$(call digest,$(SRC) LDFLAGS=$(LDFLAGS) LDLIBS=$(LDLIBS) LIBRARY_PATH=$(LIBRARY_PATH))))

# The C adapter is built outside our C++ dependency graph. Include the foreign
# sources and generated headers even when a replacement tree has older mtimes.
ifneq ($(strip $(NGBUILD)),)
BSIM_INPUTS := $(shell cd $(call quote,$(NGBUILD)) && find -L build/src/include src/src/include \
    $(addprefix src/src/spicelib/devices/,bsim4 bsim4v5 bsim4v6 bsim4v7) -type f \( -name '*.c' -o -name '*.h' \) \
    -exec $(SHA256) {} + | LC_ALL=C sort | $(SHA256))
endif
$(eval $(call stamp,out/.bsim4,$(call digest,$(RULES) $(call tool,$(CC)) $(ARCHIVER) $(NGBUILD) $(BSIM_INPUTS) DEBUG=$(DEBUG) CPATH=$(CPATH) C_INCLUDE_PATH=$(C_INCLUDE_PATH))))
$(eval $(call stamp,out/.osdi,$(call digest,$(NGSOURCE) $(shell $(SHA256) $(call quote,$(NGSOURCE)/src/osdi/osdi.h) 2>/dev/null))))
out/bsim4.a: models/bsim4/adapter.c models/bsim4/bsim4.h models/bsim4/build.sh models/bsim4/include/ngspice/config.h models/bsim4/host.h models/bsim4/revision.c models/bsim4/bridge.h out/.bsim4
	@test -n "$(NGBUILD)" || { echo 'Set NGBUILD to the configured ngspice 47 root containing src/ and build/.' >&2; exit 1; }
	MIRCH_CCACHE=$(CC_CACHE) MIRCH_DEBUG=$(DEBUG) models/bsim4/build.sh "$(NGBUILD)" $@

# Reuse each family of objects across explicit builds and the selected CLI.
ACTIVE := $(or $(strip $(file <out/models/active)),core)
ifneq ($(words $(ACTIVE)),1)
$(error Expected one model selection in out/models/active)
endif
ifeq ($(filter core bsim4 osdi models,$(ACTIVE)),)
$(error Unknown model selection in out/models/active)
endif
$(eval $(call stamp,out/.active,$(call digest,$(ACTIVE))))
inputs_core = $(OBJ)
inputs_dev = $(DEVOBJ)
inputs_bsim4 = $(B4OBJ) out/bsim4.a
inputs_osdi = $(OSDIOBJ)
inputs_models = $(MODELOBJ) out/bsim4.a
CLI_FAMILY = $(@:out/mirch-%=%)
out/mirch: private CLI_FAMILY := $(ACTIVE)
libs_bsim4 = -pthread -lm
libs_osdi = -pthread
libs_models = -pthread -lm
out/mirch: $(inputs_$(ACTIVE)) out/.active
out/mirch-core: $(inputs_core)
out/mirch-dev: $(inputs_dev)
out/mirch-bsim4: $(inputs_bsim4)
out/mirch-osdi: $(inputs_osdi)
out/mirch-models: $(inputs_models)
# Keep the last complete executable available during a relink.
out/mirch out/mirch-core out/mirch-dev out/mirch-bsim4 out/mirch-osdi out/mirch-models: out/.link
	$(CXX) $(LDFLAGS) $(filter %.o %.a,$^) $(LDLIBS) $(libs_$(CLI_FAMILY)) -o $@.tmp
	mv $@.tmp $@

$(OBJ): out/%.o: src/%.cpp out/.compile
$(DEVOBJ): out/dev/%.o: src/%.cpp out/dev/.compile
$(B4OBJ): out/bsim/%.o: src/%.cpp out/.compile
$(OSDIOBJ): out/osdi/%.o: src/%.cpp out/.compile out/.osdi
$(MODELOBJ): out/models-build/%.o: src/%.cpp out/.compile out/.osdi
$(B4OBJ): private MODEL_FLAGS = -pthread -DMIRCH_BSIM4
# Only a build can choose an alternate default CMG. Pin it in the executable,
# including on subsequent make runs. Never read an installed module's manifest.
CMG_SHA256 := $(shell LC_ALL=C grep -Ex '[0-9a-f]{64}' out/.cmg-sha256 2>/dev/null)
$(eval $(call stamp,out/.cmg,$(call digest,$(CMG_SHA256))))
out/osdi/main.o out/models-build/main.o: out/.cmg
ifneq ($(CMG_SHA256),)
out/osdi/main.o out/models-build/main.o: private CPPFLAGS += -DMIRCH_CMG_SHA256='"$(CMG_SHA256)"'
endif
$(OSDIOBJ): private MODEL_FLAGS = -pthread -DMIRCH_OSDI -I"$(NGSOURCE)/src/osdi"
$(MODELOBJ): private MODEL_FLAGS = -pthread -DMIRCH_OSDI -DMIRCH_BSIM4 -I"$(NGSOURCE)/src/osdi"
VERSION_FLAGS = -DMIRCH_BUILD_PROFILE='"$(PROFILE)"' -DMIRCH_COMPILE_ID='"$(RELEASE_ID)"'
$(DEVOBJ): private VERSION_FLAGS = -DMIRCH_BUILD_PROFILE='"$(DEV_PROFILE)"' -DMIRCH_COMPILE_ID='"$(DEV_ID)"'
$(OBJ) $(DEVOBJ) $(B4OBJ) $(OSDIOBJ) $(MODELOBJ):
	@mkdir -p $(@D)
	$(CXX_CACHE) $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(MODEL_FLAGS) $(if $(filter src/version.cpp,$<),$(VERSION_FLAGS)) -MMD -MP -c $< -o $@

# Keep test drivers incremental and track their own header dependencies.
AUTO_CHECKS := $(patsubst tests/%/check.cpp,check-%,$(wildcard tests/*/check.cpp))
CHECKS := $(addprefix out/,$(AUTO_CHECKS) check-linear check-mesh)
DRIVERS := $(CHECKS) out/logic-wallace out/sensitivity
DRIVER_OBJ := $(DRIVERS:out/%=out/drivers/%.o)
define driver_inputs
$(AUTO_CHECKS:%=$(1)/drivers/%.o): $(1)/drivers/check-%.o: tests/%/check.cpp
$(1)/drivers/check-linear.o: tests/linear/test.cpp
$(1)/drivers/check-mesh.o: tests/linear/mesh.cpp
$(1)/drivers/logic-wallace.o: tests/logic/wallace.cpp
$(1)/drivers/sensitivity.o: bench/gradients/main.cpp
$(1)/drivers/sensitivity.o $(1)/sensitivity: private THREAD_FLAGS = -pthread
endef
$(eval $(call driver_inputs,out))
$(eval $(call driver_inputs,out/dev))
$(DEVOBJ) $(DRIVER_OBJ:out/%=out/dev/%) $(DRIVERS:out/%=out/dev/%): private override CXXFLAGS = $(DEVFLAGS)
$(DRIVER_OBJ): out/.compile
$(DRIVER_OBJ:out/%=out/dev/%): out/dev/.compile
$(DRIVER_OBJ) $(DRIVER_OBJ:out/%=out/dev/%):
	@mkdir -p $(@D)
	$(CXX_CACHE) $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(THREAD_FLAGS) -UNDEBUG -MMD -MP -c $< -o $@

# Recreate each archive when the source list changes.
LIB := $(filter-out out/main.o,$(OBJ))
out/testlib.a: $(LIB)
out/dev/testlib.a: $(LIB:out/%=out/dev/%)
out/testlib.a out/dev/testlib.a: out/.archive
	$(RM) $@.tmp
	$(AR) $(ARCHIVE_FLAGS) $@.tmp $(filter %.o,$^)
	mv $@.tmp $@
$(DRIVERS): out/%: out/drivers/%.o out/testlib.a out/.link
$(DRIVERS:out/%=out/dev/%): out/dev/%: out/dev/drivers/%.o out/dev/testlib.a out/.link
$(DRIVERS) $(DRIVERS:out/%=out/dev/%):
	$(CXX) $(CXXFLAGS) $(THREAD_FLAGS) $(LDFLAGS) $(filter %.o %.a,$^) $(LDLIBS) -o $@
-include $(wildcard $(DRIVER_OBJ:.o=.d) $(DRIVER_OBJ:out/%.o=out/dev/%.d))
.PHONY: dev-unit
dev-unit: $(CHECKS:out/%=out/dev/%)
	@set -e; for t in $^; do "$$t"; done

# tools/test.py also reads this list for focused CLI checks.
CLI_EXTRA := tests/parser/parallel.py tests/logic/race.py tests/logic/session.py tests/gradients/ac.py
.PHONY: unit cli labs check-bsim4
check: unit cli labs
	@python3 tools/guide.py check
unit: $(CHECKS)
	@set -e; for t in $^; do "$$t"; done
# Follow a numeric make -j limit. The runner also caps at four and CPU affinity.
CLI_JOBS ?= $(or $(patsubst -j%,%,$(filter -j%,$(MAKEFLAGS))),1)
cli: out/mirch
	@python3 tools/test.py --no-build --test-jobs "$(CLI_JOBS)" smoke tests/*/check.py $(CLI_EXTRA)
	@python3 bench/cell/check.py --mirch $< --step 10000 --rtol .001 --feed
	@python3 bench/rc/run.py --waveforms --output out/check-rc.jsonl
# These drivers compile and link in one command. Track included headers too.
# out/corner.d already belongs to src/corner.cpp.
SINGLE_DEPS = -MMD -MP -MF $@.single.d -MT $@
SINGLE := out/corner out/check-model-cards out/check-osdi out/osdi-plan-test out/bsim-plan-test
$(SINGLE): out/.compile out/.link
-include $(wildcard $(addsuffix .single.d,$(SINGLE)))
out/corner: lab/corner/grid.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) $< $(LDFLAGS) $(LDLIBS) -o $@
labs: out/mirch out/corner
	@python3 lab/corner/check.py out/corner
	@python3 lab/observability/check.py out/mirch
	@python3 lab/periodic/check.py
	@python3 lab/channel/check.py
	@python3 lab/cascade/check.py > /dev/null
OSDI ?= out/bsimcmg.osdi
.PHONY: check-osdi check-models
out/check-model-cards: tests/model_library/check.cpp $(filter-out out/models-build/main.o,$(MODELOBJ)) out/bsim4.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) -UNDEBUG -DMIRCH_OSDI -DMIRCH_BSIM4 $(filter %.cpp %.o %.a,$^) $(LDFLAGS) $(LDLIBS) -pthread -lm -o $@
check-models: out/mirch-models out/check-model-cards
	@out/check-model-cards "$(OSDI)"
	@python3 tests/mi_device/models.py $< --osdi "$(OSDI)"
	@python3 tests/gradients/compact.py $< "$(OSDI)" --ngspice "$(NGSPICE)"
	@python3 tests/bias/compact.py $< "$(OSDI)" "$(NGSPICE)"
	@python3 tests/dc/contacts.py $< --osdi "$(OSDI)"
	@python3 tests/drain/compact.py $< --osdi "$(OSDI)"
	@python3 models/mixed/check.py $< "$(OSDI)" "$(NGSPICE)"
	@python3 tests/prebias/compact.py $< "$(OSDI)" "$(NGSPICE)"
out/check-osdi: models/osdi/device.cpp out/osdi/osdi.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) -UNDEBUG -DMIRCH_OSDI -pthread -I"$(NGSOURCE)/src/osdi" $(filter %.cpp %.o %.a,$^) $(LDFLAGS) $(LDLIBS) -o $@
out/osdi-plan-test: models/osdi/plan_test.cpp out/osdi/osdi.o out/osdi/source.o out/osdi/device.o out/osdi/bipolar.o out/osdi/bipolar_base.o out/osdi/junction_diode.o out/osdi/compiled_plan.o out/osdi/physics_ir.o out/osdi/physics_models.o out/osdi/vswitch.o out/osdi/physics_simd.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) -pthread -UNDEBUG -DMIRCH_OSDI $(LDFLAGS) $(filter %.cpp %.o %.a,$^) $(LDLIBS) -o $@
check-osdi: out/mirch-osdi out/check-osdi out/osdi-plan-test
	@out/check-osdi "$(OSDI)"
	@out/osdi-plan-test "$(OSDI)"
	@python3 models/osdi/plan.py $< "$(OSDI)"
	@python3 models/osdi/check.py $< "$(OSDI)" "$(NGSPICE)" "$(XYCE)"
out/bsim-plan-test: models/bsim4/plan_test.cpp out/bsim/bsim.o out/bsim/source.o out/bsim/device.o out/bsim/bipolar.o out/bsim/bipolar_base.o out/bsim/junction_diode.o out/bsim/compiled_plan.o out/bsim/physics_ir.o out/bsim/physics_models.o out/bsim/vswitch.o out/bsim/physics_simd.o out/bsim4.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(SINGLE_DEPS) -pthread -UNDEBUG -DMIRCH_BSIM4 $(LDFLAGS) $(filter %.cpp %.o %.a,$^) $(LDLIBS) -lm -o $@
check-bsim4: out/mirch-bsim4 out/bsim-plan-test
	@out/bsim-plan-test
	@python3 models/bsim4/check.py out/bsim4.a --ngspice "$(NGSPICE)"
	@python3 models/bsim4/circuits.py $< "$(NGSPICE)"
	@python3 models/bsim4/reuse.py $<
	@python3 models/bsim4/plan.py $<
	@python3 tests/transient/compact_feedback.py $<
	@python3 tests/bdf_quality/check.py $< --compact
	@python3 tests/bdf/edges.py $< bulk stack
	@python3 tests/parser/bins.py $< --ngspice "$(NGSPICE)"
	@python3 tests/statistical/compact.py $< "$(NGSPICE)"
	@$< tests/transient/bsim.cir >/dev/null

-include $(wildcard $(DEVOBJ:.o=.d) $(OBJ:.o=.d) $(B4OBJ:.o=.d) $(OSDIOBJ:.o=.d) $(MODELOBJ:.o=.d))
ifneq ($(filter shared check-shared out/libmirch.% out/shared/%,$(MAKECMDGOALS)),)
include lib/shared.mk
endif
