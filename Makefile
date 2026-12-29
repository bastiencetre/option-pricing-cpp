# Local settings (compiler, build directory) go in config.mk, which git ignores.
-include config.mk

BUILD_DIR ?= build
CXXFLAGS  ?= -O2
PYTHON    ?= python3
WARNINGS  := -Wall -Wextra -Wpedantic -Wshadow -Wconversion
ifdef WERROR
WARNINGS  += -Werror
endif
# -ffast-math is left out on purpose: it breaks the handling of NaN and infinity.
FLAGS     := -std=c++20 $(WARNINGS) -Iinclude $(CXXFLAGS)

# Test suites, in the order in which they make sense.
SUITES    := normal price greeks implied_vol monte_carlo finite_difference hedging

LIB       := $(BUILD_DIR)/libpricing.a
OBJECTS   := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(wildcard src/*.cpp))
TEST_BINS := $(SUITES:%=$(BUILD_DIR)/test_%)

# Python module. The headers of Python and pybind11 are system headers: no warning from them.
# Deferred variables: Python is only called by the targets that need it.
MODULE_DIR = $(BUILD_DIR)/python
MODULE     = $(MODULE_DIR)/option_pricing.stamp
PY_INCLUDE = $(patsubst -I%,-isystem %,$(shell $(PYTHON) -m pybind11 --includes))
PY_SUFFIX  = $(shell $(PYTHON) -m pybind11 --extension-suffix)
ifeq ($(shell uname),Darwin)
PY_LDFLAGS = -undefined dynamic_lookup
endif

.PHONY: all test sanitize python test-python studies clean help
all: $(LIB) $(TEST_BINS)

help:
	@echo "make                 build the library and the tests"
	@echo "make test            run every test suite"
	@echo "make test-<suite>    run one suite: $(SUITES)"
	@echo "make python          build the Python module in $(MODULE_DIR)"
	@echo "make test-python     test the Python module"
	@echo "make studies         recompute every number and figure of the README"
	@echo "make sanitize        run the tests with the address and undefined-behaviour sanitizers"
	@echo "make clean           remove $(BUILD_DIR)"

# Every suite runs, even after a failure; the exit code is 1 if one of them failed.
test: $(TEST_BINS)
	@status=0; for t in $(TEST_BINS); do "$$t" || status=1; done; exit $$status

python: $(MODULE)

test-python: $(MODULE)
	@PYTHONPATH=$(MODULE_DIR) PYTHONDONTWRITEBYTECODE=1 \
	    $(PYTHON) -m pytest -q -p no:cacheprovider tests/python

# The timings run last and alone, so that nothing else uses the processor.
studies: $(MODULE)
	@for s in monte_carlo finite_differences hedging timings; do \
	    PYTHONPATH=$(MODULE_DIR) PYTHONDONTWRITEBYTECODE=1 $(PYTHON) studies/$$s.py || exit 1; done

test-%: $(BUILD_DIR)/test_%
	@"$<"

# Without -fno-sanitize-recover, undefined behaviour is printed but the program still succeeds.
sanitize:
	@$(MAKE) test BUILD_DIR=$(BUILD_DIR)/sanitize \
	    CXXFLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
	    -fno-sanitize-recover=all"

clean:
	rm -rf $(BUILD_DIR)

$(LIB): $(OBJECTS)
	@rm -f $@
	ar rcs $@ $^

# The name of the module depends on the Python version, hence the stamp file.
$(MODULE): python/module.cpp $(wildcard src/*.cpp src/*.hpp include/pricing/*.hpp) Makefile
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -shared -fPIC -fvisibility=hidden $(PY_INCLUDE) $(PY_LDFLAGS) \
	    python/module.cpp src/*.cpp -o $(MODULE_DIR)/option_pricing$(PY_SUFFIX)
	@touch $@

$(BUILD_DIR)/%.o: src/%.cpp Makefile
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/test_%: tests/test_%.cpp $(LIB) Makefile
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -MMD -MP $< $(LIB) -o $@

-include $(wildcard $(BUILD_DIR)/*.d)
