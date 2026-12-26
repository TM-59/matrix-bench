CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/power.c
HEADERS := src/power.h

.PHONY: all test check clean
all: test_power

test_power: $(MODEL) tests/test_power.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_power.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_power
	./test_power

# Build and tests.
check: all test

clean:
	rm -f test_power theory_figs
