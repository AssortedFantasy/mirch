# Cross-build on Linux with Ubuntu's 64-bit MinGW POSIX thread model.
# Run python3 packaging/prepare.py --windows [--fetch] first.
CXX := x86_64-w64-mingw32-g++-posix
CC := x86_64-w64-mingw32-gcc-posix
AR := x86_64-w64-mingw32-ar
RC := x86_64-w64-mingw32-windres
DIR := out/windows
FLAGS := -Isrc -std=c++20 -ffp-contract=off -O3 -Wall -Wextra -Wpedantic -DMIRCH_BSIM4 -DMIRCH_OSDI -I$(DIR)/ng/src/osdi -pthread
LIBS := -static -pthread -lbcrypt
OBJ := $(patsubst src/%.cpp,$(DIR)/%.o,$(filter-out src/main.cpp,$(wildcard src/*.cpp)))
ID := $(firstword $(shell { sha256sum packaging/windows.mk; $(CXX) --version; } | sha256sum))
CACHE := $(shell command -v ccache)
.DELETE_ON_ERROR:
.PHONY: all
all: $(DIR)/mirch.exe $(DIR)/libmirch.dll

$(DIR)/mirch.exe: $(DIR)/main.o $(DIR)/manifest.o $(OBJ) $(DIR)/bsim4.a
	$(CXX) $^ $(LIBS) -Wl,--stack,8388608 -o $@
$(DIR)/libmirch.dll: $(DIR)/api.o $(OBJ) $(DIR)/bsim4.a
	$(CXX) -shared $^ $(LIBS) -o $@
$(DIR)/api.o: lib/api.cpp
	$(CACHE) $(CXX) $(FLAGS) -DMIRCH_BUILD_DLL -MMD -MP -c $< -o $@
$(DIR)/manifest.o: packaging/windows.manifest
	echo '1 24 "$<"' | $(RC) --preprocessor=$(CC) --preprocessor-arg=-E --preprocessor-arg=-xc -J rc -O coff -o $@
$(DIR)/version.o: FLAGS += -DMIRCH_BUILD_PROFILE='"release"' -DMIRCH_COMPILE_ID='"$(ID)"'
$(DIR)/%.o: src/%.cpp
	$(CACHE) $(CXX) $(FLAGS) -MMD -MP -c $< -o $@
$(DIR)/bsim4.a: $(DIR)/ng/build/src/include/ngspice/config.h models/bsim4/build.sh \
                 $(wildcard models/bsim4/*.c models/bsim4/*.h models/bsim4/include/ngspice/*.h)
	CC=$(CC) AR=$(AR) MIRCH_CCACHE=$(CACHE) models/bsim4/build.sh $(DIR)/ng $@
$(OBJ) $(DIR)/main.o $(DIR)/api.o $(DIR)/bsim4.a: packaging/windows.mk | $(DIR)
$(DIR):
	mkdir -p $@
-include $(wildcard $(DIR)/*.d)
