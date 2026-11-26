CXX := g++
CXX_FLAGS := -std=c++23 -Wall -Werror -O3 -march=native -I./triangle -DUSE_EXACT_CURVE_QUERY
DEP_FLAGS := -MMD -MP
LINK_FLAGS :=
LIBS := ./triangle/triangle.o
OBJ := ./artifacts/geom.o ./artifacts/sampler.o ./artifacts/curve.o \
	   ./artifacts/render.o ./artifacts/mesh.o ./artifacts/annealing.o \
	   ./artifacts/surface.o ./artifacts/main.o
DEP := $(OBJ:.o=.d)
TARGET := srf

all: $(OBJ)
	$(CXX) $(LINK_FLAGS) $(LIBS) $(OBJ) -o $(TARGET)

./artifacts/%.o: %.cpp
	@mkdir -p ./artifacts
	$(CXX) -c $(CXX_FLAGS) $(DEP_FLAGS) $< -o $@

-include $(DEP)

.PHONY: all clean

clean:
	rm -rf ./artifacts $(TARGET)
