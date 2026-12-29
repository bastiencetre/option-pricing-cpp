# Local settings (compiler, build directory) go in config.mk, which git ignores.
-include config.mk

BUILD_DIR ?= build
CXXFLAGS  ?= -O2
WARNINGS  := -Wall -Wextra -Wpedantic -Wshadow -Wconversion
ifdef WERROR
WARNINGS  += -Werror
endif
# -ffast-math is left out on purpose: it breaks the handling of NaN and infinity.
FLAGS     := -std=c++20 $(WARNINGS) -Iinclude $(CXXFLAGS)

# Test suites, in the order in which they make sense.
SUITES    := normal price greeks implied_vol monte_carlo finite_difference

LIB       := $(BUILD_DIR)/libpricing.a
OBJECTS   := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(wildcard src/*.cpp))
TEST_BINS := $(SUITES:%=$(BUILD_DIR)/test_%)

.PHONY: all test sanitize clean help
all: $(LIB) $(TEST_BINS)

help:
	@echo "make                 build the library and the tests"
	@echo "make test            run every test suite"
	@echo "make test-<suite>    run one suite: $(SUITES)"
	@echo "make sanitize        run the tests with the address and undefined-behaviour sanitizers"
	@echo "make clean           remove $(BUILD_DIR)"

# Every suite runs, even after a failure; the exit code is 1 if one of them failed.
test: $(TEST_BINS)
	@status=0; for t in $(TEST_BINS); do "$$t" || status=1; done; exit $$status

test-%: $(BUILD_DIR)/test_%
	@"$<"

sanitize:
	@$(MAKE) test BUILD_DIR=$(BUILD_DIR)/sanitize \
	    CXXFLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined"

clean:
	rm -rf $(BUILD_DIR)

$(LIB): $(OBJECTS)
	@rm -f $@
	ar rcs $@ $^

$(BUILD_DIR)/%.o: src/%.cpp Makefile
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/test_%: tests/test_%.cpp $(LIB) Makefile
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -MMD -MP $< $(LIB) -o $@

-include $(wildcard $(BUILD_DIR)/*.d)
