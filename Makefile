BUILD_DIR ?= build
DEBUG_BUILD_DIR ?= build-debug
Libint2_ROOT ?= $(wildcard $(HOME)/libint/build/install)
ecpint_ROOT ?= $(wildcard $(HOME)/libecpint/build/install)
CMAKE_ARGS ?=
CMAKE_ROOTS = $(if $(Libint2_ROOT),-DLibint2_ROOT="$(Libint2_ROOT)") \
              $(if $(ecpint_ROOT),-Decpint_ROOT="$(ecpint_ROOT)")

.PHONY: all MP2 debug clean

all: MP2

MP2:
	cmake -S . -B "$(BUILD_DIR)" $(CMAKE_ROOTS) -DCMAKE_BUILD_TYPE=Release $(CMAKE_ARGS)
	cmake --build "$(BUILD_DIR)" --target MP2
	cmake -E copy_if_different "$(BUILD_DIR)/MP2" MP2

debug:
	cmake -S . -B "$(DEBUG_BUILD_DIR)" $(CMAKE_ROOTS) -DCMAKE_BUILD_TYPE=Debug $(CMAKE_ARGS)
	cmake --build "$(DEBUG_BUILD_DIR)" --target MP2
	cmake -E copy_if_different "$(DEBUG_BUILD_DIR)/MP2" MP2

clean:
	if test -f "$(BUILD_DIR)/CMakeCache.txt"; then cmake --build "$(BUILD_DIR)" --target clean; fi
	if test -f "$(DEBUG_BUILD_DIR)/CMakeCache.txt"; then cmake --build "$(DEBUG_BUILD_DIR)" --target clean; fi
	cmake -E rm -f MP2
