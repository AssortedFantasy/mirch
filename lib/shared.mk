# Optional in-process interface. Keep PIC objects separate from CLI builds.
# The default follows the installed model selection. Choose NATIVE=core,
# bsim4, osdi or models explicitly to build a different variant.
NATIVE ?= $(ACTIVE)
ifneq ($(words $(NATIVE)),1)
$(error Select exactly one NATIVE model family)
endif
ifeq ($(filter core bsim4 osdi models,$(NATIVE)),)
$(error Unknown NATIVE model selection)
endif
SO := $(if $(filter Darwin,$(HOST_OS)),dylib,so)
SHARED := out/libmirch.$(SO)
PIC := out/shared/$(NATIVE)
PIC_OBJ := $(patsubst src/%.cpp,$(PIC)/%.o,$(filter-out src/main.cpp,$(SRC))) $(PIC)/api.o
PIC_BSIM := $(filter bsim4 models,$(NATIVE))
PIC_OSDI := $(filter osdi models,$(NATIVE))
PIC_FLAGS = -fPIC -fvisibility=hidden -fvisibility-inlines-hidden -pthread \
            $(if $(PIC_BSIM),-DMIRCH_BSIM4) $(if $(PIC_OSDI),-DMIRCH_OSDI -I"$(NGSOURCE)/src/osdi")
ifeq ($(HOST_OS),Darwin)
SHARED_FLAGS = -dynamiclib -Wl,-install_name,@rpath/$(notdir $(SHARED))
else
SHARED_FLAGS = -shared -Wl,-z,defs
endif
$(eval $(call stamp,out/shared/.selection,$(call digest,$(NATIVE))))
$(eval $(call stamp,$(PIC)/.flags,$(call digest,$(PIC_FLAGS) $(shell $(SHA256) lib/shared.mk))))
$(filter-out $(PIC)/api.o,$(PIC_OBJ)): $(PIC)/%.o: src/%.cpp
$(PIC)/api.o: lib/api.cpp
$(PIC_OBJ): out/.compile $(PIC)/.flags $(if $(PIC_OSDI),out/.osdi)
	@mkdir -p $(@D)
	$(CXX_CACHE) $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(PIC_FLAGS) $(if $(filter src/version.cpp,$^),$(VERSION_FLAGS)) -MMD -MP -c $(filter %.cpp,$^) -o $@
.PHONY: shared
shared: $(SHARED)
$(SHARED): $(PIC_OBJ) $(if $(PIC_BSIM),out/bsim4.a) out/shared/.selection out/.link
	$(CXX) $(SHARED_FLAGS) $(LDFLAGS) $(filter %.o %.a,$^) $(LDLIBS) -pthread -lm -o $@.tmp
	mv $@.tmp $@
-include $(wildcard $(PIC_OBJ:.o=.d))
.PHONY: check-shared
check-shared: $(SHARED)
	$(CC) -std=c11 -Wall -Wextra -UNDEBUG lib/check.c -Lout -lmirch -lm -Wl,-rpath,"$(abspath out)" -o out/check-shared
	out/check-shared
	python3 lib/check.py
