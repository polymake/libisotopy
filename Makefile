MAX_DELTA ?= 20
ARCH ?= -march=native

STD = -std=c++20
WARN = -Wall -Wextra
RELEASE = -O3 -flto=auto -DNDEBUG
DEPFLAGS = -MMD -MP
CPPFLAGS = -Iinclude -DMAX_DELTA=$(MAX_DELTA)
CXXFLAGS = $(STD) $(WARN) $(RELEASE) $(ARCH) -fPIC $(SYSROOT)
DEBUG_CXXFLAGS = $(STD) $(WARN) -g -O1 -D_GLIBCXX_DEBUG -D_GLIBCXX_DEBUG_BACKTRACE $(SYSROOT)
WASM_CXXFLAGS = $(STD) $(WARN) $(RELEASE) -fexceptions
POLYMAKE_WFLAGS = -Wall -Wextra -Wshadow -Wconversion -Wsign-compare -Werror
EMCXX ?= em++
EMAR ?= emar

ifeq ($(shell uname -s),Darwin)
    TARGET = libisotopy.dylib
    SDK_PATH = /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk
    SYSROOT = -isysroot $(SDK_PATH) -isystem $(SDK_PATH)/usr/include/c++/v1
    ORIGIN = @loader_path
else
    TARGET = libisotopy.so
    ORIGIN = \$$ORIGIN
endif

empty :=
space := $(empty) $(empty)
updir = $(subst $(space),/,$(patsubst %,..,$(subst /, ,$(@D))))
LINK_LIB = -L. -Wl,-rpath,$(ORIGIN)/$(updir) -lisotopy

SRC = $(wildcard src/*.cpp)
TEST_SRC = tests/isotopy_graph.cpp tests/isotopy_surface.cpp tests/haas.cpp
BATCH_SRC = tests/isotopy_graph_batch.cpp
BENCHMARK_SRC = tests/isotopy_graph_benchmark.cpp
PROFILING_SRC = tests/isotopy_graph_profiling.cpp
SURFACE_BENCHMARK_SRC = tests/isotopy_surface_benchmark.cpp

release = $(patsubst %.cpp,obj/release/%.o,$(1))
debug = $(patsubst %.cpp,obj/debug/%.o,$(1))
wasm = $(patsubst %.cpp,obj/wasm/%.o,$(1))

TEST_BIN = bin/tests/isotopy_graph_test
DEBUG_BIN = bin/tests/isotopy_graph_debug
FULL_BIN = bin/isotopy_graph_full
BENCHMARK_BIN = bin/benchmarks/isotopy_graph_benchmark
PROFILING_BIN = bin/isotopy_graph_profiling
SURFACE_BENCHMARK_BIN = bin/benchmarks/isotopy_surface_benchmark
WASM_LIB = libisotopy_wasm.a
TEST_YAML = tests/isotopy_tests.yaml

define write_if_changed
	@mkdir -p $(@D)
	@echo '$(1)' | cmp -s - $@ || echo '$(1)' > $@
endef

define link
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(filter %.o,$^) -o $@ $(LINK_LIB)
endef

.PHONY: all test test_full benchmark benchmark_surface profiling debug_test polymake_ready_test \
        gpu_test gpu_ptxas gpu_cuda emscripten docs clean FORCE

all: $(TARGET)

$(TARGET): $(call release,$(SRC))
	$(CXX) $(CXXFLAGS) -shared $^ -o $@

test: $(TEST_BIN)
	./$<

test_full: $(FULL_BIN) $(TEST_YAML)
	./$<

benchmark: $(BENCHMARK_BIN) $(TEST_YAML)
	./$<

benchmark_surface: $(SURFACE_BENCHMARK_BIN)
	./$<

profiling: $(PROFILING_BIN) $(TEST_YAML)
	./$<

debug_test: $(DEBUG_BIN)
	./$<

polymake_ready_test:
	$(CXX) $(STD) $(CPPFLAGS) $(POLYMAKE_WFLAGS) -fsyntax-only $(SRC)

$(TEST_BIN): $(call release,$(TEST_SRC)) $(TARGET)
	$(link)

$(FULL_BIN): $(call release,$(TEST_SRC) $(BATCH_SRC)) $(TARGET)
	$(link)

$(BENCHMARK_BIN): $(call release,$(BENCHMARK_SRC)) $(TARGET)
	$(link)

$(PROFILING_BIN): $(call release,$(PROFILING_SRC)) $(TARGET)
	$(link)

$(SURFACE_BENCHMARK_BIN): $(call release,$(SURFACE_BENCHMARK_SRC)) $(TARGET)
	$(link)

$(DEBUG_BIN): $(call debug,$(SRC) $(TEST_SRC))
	@mkdir -p $(@D)
	$(CXX) $(DEBUG_CXXFLAGS) $^ -o $@ -lstdc++exp

$(TEST_YAML): $(TEST_YAML).xz
	xz -dc $< > $@

obj/release/%.o: %.cpp obj/release/.flags
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

obj/debug/%.o: %.cpp obj/debug/.flags
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(DEBUG_CXXFLAGS) $(DEPFLAGS) -c $< -o $@

obj/release/.flags: FORCE
	$(call write_if_changed,$(CXX) $(CPPFLAGS) $(CXXFLAGS))

obj/debug/.flags: FORCE
	$(call write_if_changed,$(CXX) $(CPPFLAGS) $(DEBUG_CXXFLAGS))

GPU_DIR = gpu
GPU_HEADERS = $(addprefix $(GPU_DIR)/,isotopy_gpu.cuh isotopy_viro.h isotopy_types.h isotopy_batch.h) \
              tests/test_env.h
GPU_TEST_SRC = tests/isotopy_gpu.cpp
GPU_TEST_BIN = bin/tests/isotopy_gpu_test
GPU_TSAN_BIN = bin/tests/isotopy_gpu_tsan
GPU_STAGES ?= 1 2 3 4 5
GPU_STAGE_BINS = $(GPU_STAGES:%=bin/tests/isotopy_gpu_stage%)
GPU_MAX_DELTA ?= 9
GPU_DEVICE_TABLE ?= 0
GPU_FKYAML ?= 0
NVCC ?= nvcc
CUDA_ARCH ?= sm_75
NVCC_CCBIN ?=
NVCC_EXTRA ?=

GPU_DEFS = -DMAX_DELTA=$(MAX_DELTA) -DISOTOPY_GPU_MAX_DELTA=$(GPU_MAX_DELTA)
ifeq ($(GPU_DEVICE_TABLE),1)
GPU_DEFS += -DISOTOPY_GPU_DEVICE_TABLE
endif
ifeq ($(GPU_FKYAML),1)
GPU_DEFS += -DISOTOPY_HAVE_FKYAML
endif
ifeq ($(origin GPU_STOP_AFTER),command line)
GPU_CUDA_BIN = bin/isotopy_gpu_stage$(GPU_STOP_AFTER)
GPU_DEFS += -DISOTOPY_GPU_STOP_AFTER=$(GPU_STOP_AFTER)
else
GPU_CUDA_BIN = bin/isotopy_gpu_cuda
endif

GPU_INC = -Iinclude -I$(GPU_DIR) -Itests
GPU_HOST_FLAGS = -pthread -DISOTOPY_HAVE_FKYAML $(GPU_INC)
GPU_SHIM_FLAGS = $(STD) $(WARN) -O1 $(GPU_HOST_FLAGS) $(GPU_DEFS)
NVCCFLAGS = -arch=$(CUDA_ARCH) -std=c++17 -O3 -lineinfo $(GPU_INC) $(GPU_DEFS) \
            $(if $(NVCC_CCBIN),-ccbin $(NVCC_CCBIN)) $(NVCC_EXTRA)
GPU_HOST_DEPS = $(GPU_TEST_SRC) $(GPU_HEADERS) $(TARGET) obj/gpu/.flags

gpu_test: $(GPU_TEST_BIN) $(GPU_STAGE_BINS) $(GPU_TSAN_BIN) $(TEST_YAML)
	@echo "== $(GPU_TEST_BIN)"
	@./$(GPU_TEST_BIN)
	@for t in $(GPU_STAGE_BINS); do echo "== $$t"; ./$$t "[stages]" || exit 1; done
	@echo "== $(GPU_TSAN_BIN)"
	@./$(GPU_TSAN_BIN) "[threaded]"

$(GPU_TEST_BIN): $(GPU_HOST_DEPS)
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(GPU_HOST_FLAGS) -DISOTOPY_GPU_MAX_DELTA=$(GPU_MAX_DELTA) \
	  $< -o $@ $(LINK_LIB)

bin/tests/isotopy_gpu_stage%: $(GPU_HOST_DEPS)
	@mkdir -p $(@D)
	$(CXX) $(GPU_SHIM_FLAGS) -DISOTOPY_GPU_STOP_AFTER=$* $< -o $@ $(LINK_LIB)

$(GPU_TSAN_BIN): $(GPU_HOST_DEPS)
	@mkdir -p $(@D)
	$(CXX) $(GPU_SHIM_FLAGS) -g -fsanitize=thread -DISOTOPY_GPU_HOST_WARP $< -o $@ $(LINK_LIB)

gpu_ptxas: $(GPU_DIR)/isotopy_gpu.cu $(GPU_HEADERS) obj/gpu/.flags
	$(NVCC) $(NVCCFLAGS) -Xptxas -v -c $< -o obj/gpu/isotopy_gpu_device.o

gpu_cuda: $(GPU_CUDA_BIN)

$(GPU_CUDA_BIN): $(GPU_DIR)/isotopy_gpu.cu $(GPU_HEADERS) $(TARGET) obj/gpu/.flags
	@mkdir -p $(@D)
	$(NVCC) $(NVCCFLAGS) -DISOTOPY_GPU_MAIN $< -o $@ \
	  -L. -Xlinker -rpath -Xlinker $(ORIGIN)/$(updir) -lisotopy

obj/gpu/.flags: FORCE
	$(call write_if_changed,$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(GPU_SHIM_FLAGS) $(NVCC) $(NVCCFLAGS))

emscripten: $(WASM_LIB)

$(WASM_LIB): $(call wasm,$(SRC))
	rm -f $@
	$(EMAR) rcs $@ $^

obj/wasm/%.o: %.cpp obj/wasm/.flags
	@mkdir -p $(@D)
	$(EMCXX) $(CPPFLAGS) $(WASM_CXXFLAGS) $(DEPFLAGS) -c $< -o $@

obj/wasm/.flags: FORCE
	$(call write_if_changed,$(EMCXX) $(CPPFLAGS) $(WASM_CXXFLAGS))

docs:
	doxygen Doxyfile

clean:
	rm -rf obj bin $(TARGET) $(WASM_LIB) $(TEST_YAML)

-include $(wildcard obj/*/*/*.d)
