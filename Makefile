FC      ?= gfortran
FFLAGS  ?= -O2 -g -fopenmp -std=f2008 -Wall -Wno-unused-dummy-argument
AR      ?= ar
ARFLAGS ?= rcs

BUILD := build
LIB   := $(BUILD)/libcascadia.a

SRC := \
  src/kinds.f90 \
  src/grid.f90 \
  src/bc.f90 \
  src/flux.f90 \
  src/integrate.f90 \
  src/stats.f90 \
  src/io.f90 \
  src/solver.f90 \
  src/cascadia.f90

OBJ := $(patsubst src/%.f90,$(BUILD)/%.o,$(SRC))

EXAMPLES := $(BUILD)/advect2d
TESTS    := $(BUILD)/test_grid $(BUILD)/test_advect

.PHONY: all test clean
all: $(LIB) $(EXAMPLES) $(TESTS)

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/%.o: src/%.f90 | $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) -c $< -o $@

$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $(OBJ)

$(BUILD)/advect2d: examples/advect2d.f90 $(LIB)
	$(FC) $(FFLAGS) -I$(BUILD) $< $(LIB) -o $@

$(BUILD)/test_%: tests/test_%.f90 $(LIB)
	$(FC) $(FFLAGS) -I$(BUILD) $< $(LIB) -o $@

test: $(TESTS)
	@for t in $(TESTS); do echo "-- $$t"; $$t || exit 1; done

clean:
	rm -rf $(BUILD)
