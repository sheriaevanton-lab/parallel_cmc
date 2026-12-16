CXX       := mpicxx
SEQ_CXX   ?= g++
ARCH      ?= sm_60
HOST_COMP ?= mpicc
NVCC      ?= nvcc

COMMON_FLAGS := -O2 -std=c++17 -Wall -Wextra -I. -Isrc -MMD -MP
CXXFLAGS := $(COMMON_FLAGS) -fopenmp -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX
NVCCFLAGS ?= -O3 -std=c++14
CUDA_FLAGS = -arch=$(ARCH) -ccbin=$(HOST_COMP)
OBJ_DIR := build
BIN := prog

COMMON := main.cpp src/backend/sequential.cpp src/geometry/geometry.cpp \
          src/problem_data/decomposition.cpp src/problem_data/problem_data.cpp \
          src/solver/solver.cpp src/utils/utils.cpp
SRCS := $(COMMON) src/backend/mpi.cpp src/backend/openmp.cpp
OBJS := $(patsubst %.cpp,$(OBJ_DIR)/%.o,$(SRCS))
SEQ_OBJS := $(patsubst %.cpp,$(OBJ_DIR)/seq/%.o,$(COMMON))
GPU_DIR := $(OBJ_DIR)/cuda-$(ARCH)
GPU_OBJS := $(patsubst %.cpp,$(GPU_DIR)/%.o,$(SRCS) src/backend/cuda.cpp)
KERNELS := $(GPU_DIR)/src/backend/cuda_device.o

all: $(BIN)
seq: prog_seq
cuda: prog_cuda

$(BIN): $(OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ $(LDLIBS) -o $@

prog_seq: $(SEQ_OBJS)
	$(SEQ_CXX) $(COMMON_FLAGS) $(LDFLAGS) $^ -o $@

prog_cuda: $(GPU_OBJS) $(KERNELS)
	$(NVCC) $(CUDA_FLAGS) -Xcompiler=-fopenmp $(LDFLAGS) $^ $(LDLIBS) -lstdc++ -o $@

$(OBJ_DIR)/seq/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(SEQ_CXX) $(COMMON_FLAGS) -DSEQ_ONLY -c $< -o $@

$(GPU_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -DWITH_CUDA -c $< -o $@

$(KERNELS): src/backend/cuda_device.cu src/backend/cuda_device.hpp src/utils/timings.hpp
	@mkdir -p $(dir $@)
	$(NVCC) $(CUDA_FLAGS) $(NVCCFLAGS) -I. -Isrc -c $< -o $@

$(OBJ_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@

-include $(OBJS:.o=.d) $(SEQ_OBJS:.o=.d) $(GPU_OBJS:.o=.d)

clean:
	rm -rf $(OBJ_DIR) $(BIN) prog_seq prog_cuda

.PHONY: all seq cuda prog_cuda clean
