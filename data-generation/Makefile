CC = gcc
CFLAGS = -std=c11 -O3 -Wall -Wextra -Wpedantic
CPPFLAGS = -Iinclude
LDLIBS = -lm

BUILD = build
MODULES = geometry random pcg32min paths utils
OBJECTS = $(addprefix $(BUILD)/,$(addsuffix .o,$(MODULES)))
PROGRAMS = main main_spectrum tau_exp_main tau_exp_main_spectrum
TESTS = $(addprefix $(BUILD)/,test_geometry test_random test_paths test_utils)

.PHONY: all test clean
all: $(PROGRAMS) $(TESTS)

$(BUILD):
	mkdir -p $@

$(BUILD)/%.o: src/%.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

$(BUILD)/test_%: tests/test_%.c $(OBJECTS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $^ $(LDLIBS) -o $@

$(PROGRAMS): %: %.c $(OBJECTS) $(BUILD)/run_common.o
	$(CC) $(CPPFLAGS) $(CFLAGS) $^ $(LDLIBS) -o $@

test: $(TESTS)
	@set -e; for t in $(TESTS); do ./$$t; done

clean:
	rm -rf $(BUILD) $(PROGRAMS)

-include $(OBJECTS:.o=.d) $(BUILD)/run_common.d
.SECONDARY: $(OBJECTS)
