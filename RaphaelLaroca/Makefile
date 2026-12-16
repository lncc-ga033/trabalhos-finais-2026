# Incompressible Navier-Stokes (2D, Taylor-Hood) with MFEM -- serial build.
#
# MFEM is expected as a serial, in-source build at $(MFEM_DIR), built with
# SuiteSparse (UMFPACK) by ./build_deps.sh. MFEM's generated config.mk supplies
# the compiler, flags and link line (including SuiteSparse/BLAS/LAPACK).

MFEM_DIR ?= extern/mfem
include $(MFEM_DIR)/config/config.mk

TARGET  := ns
SRC_DIR := src
INC_DIR := headers
OBJ_DIR := build

SRCS := $(wildcard $(SRC_DIR)/*.cpp)
OBJS := $(SRCS:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o)
DEPS := $(OBJS:.o=.d)

CXX      := $(MFEM_CXX)
CXXFLAGS := $(MFEM_FLAGS) -I$(INC_DIR) -Wall -MMD -MP
LDLIBS   := $(MFEM_LIBS)

.PHONY: all clean run

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp | $(OBJ_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(OBJ_DIR):
	mkdir -p $@

run: $(TARGET)
	./$(TARGET)

clean:
	rm -rf $(OBJ_DIR) $(TARGET)

-include $(DEPS)
