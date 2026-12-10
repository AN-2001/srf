CXX := g++
CXX_FLAGS := -O3 -std=c++26 -Wall -Werror -march=native -I./triangle -fPIC  $(shell python3 -m pybind11 --includes)  # -DUSE_EXACT_CURVE_QUERY
DEP_FLAGS := -MMD -MP
LINK_FLAGS := -shared
TRIANGLE = ./triangle/triangle.o
LIBS := -lm $(TRIANGLE)
OBJ := ./artifacts/geom.o ./artifacts/sampler.o ./artifacts/curve.o \
	   ./artifacts/render.o ./artifacts/mesh.o ./artifacts/random.o \
	   ./artifacts/surface.o ./artifacts/annealing.o ./artifacts/integrator.o \
	   ./artifacts/triBvh.o ./artifacts/quadratureUnits.o ./artifacts/pointBvh.o \
	   ./artifacts/quadTree.o ./artifacts/bindings.o

DEP := $(OBJ:.o=.d)
TARGET := ./artifacts/libSrf$(shell python3 -m pybind11 --extension-suffix)

all: $(TRIANGLE) $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(LINK_FLAGS) $(LIBS) $(OBJ) -o $(TARGET)
	PYTHONPATH=./artifacts stubgen -m libSrf -o ./artifacts

./artifacts/%.o: %.cpp
	@mkdir -p ./artifacts
	$(CXX) -c $(CXX_FLAGS) $(DEP_FLAGS) $< -o $@

$(TRIANGLE):
	make -C ./triangle trilibrary

-include $(DEP)

.PHONY: all clean

clean:
	rm -rf ./artifacts
