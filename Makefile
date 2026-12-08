CC      ?= cc
CFLAGS  ?= -std=c11 -O3 -Wall -Wextra -pedantic
LDLIBS  := -lm

.PHONY: all test test-long clean

all: primes

primes: main.o sieve.o
	$(CC) $(CFLAGS) -o $@ main.o sieve.o $(LDLIBS)

main.o: main.c sieve.h
sieve.o: sieve.c sieve.h

tests/unit_test: tests/unit_test.c tests/ref.h sieve.o sieve.h
	$(CC) $(CFLAGS) -I. -o $@ tests/unit_test.c sieve.o $(LDLIBS)

tests/refprimes: tests/refprimes.c tests/ref.h
	$(CC) $(CFLAGS) -o $@ tests/refprimes.c

# Fast tests: unit tests + command-line tests.
test: primes tests/unit_test tests/refprimes
	./tests/unit_test
	./test.sh

# Adds pi(10^9) and pi(10^10) (about a minute in total).
test-long: primes tests/refprimes
	./test.sh --long

clean:
	rm -f primes *.o tests/unit_test tests/refprimes
