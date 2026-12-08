CC      ?= cc
CFLAGS  ?= -std=c11 -O3 -Wall -Wextra -pedantic
LDLIBS  := -lm
OMPFLAGS ?= -fopenmp

.PHONY: all test test-long omp test-omp bench clean

all: primes

primes: main.o sieve.o
	$(CC) $(CFLAGS) -o $@ main.o sieve.o $(LDLIBS)

main.o: main.c sieve.h
sieve.o: sieve.c sieve.h

tests/unit_test: tests/unit_test.c tests/ref.h sieve.o sieve.h
	$(CC) $(CFLAGS) -I. -o $@ tests/unit_test.c sieve.o $(LDLIBS)

tests/refprimes: tests/refprimes.c tests/ref.h
	$(CC) $(CFLAGS) -o $@ tests/refprimes.c

# OpenMP version (omp/README.md): main.c compiled with OpenMP (which adds the
# -j option), linked with omp/sieve_omp.c.
# Threads: -j T, else OMP_NUM_THREADS, else one per core.
omp: omp/primes_omp

omp/main_omp.o: main.c sieve.h
	$(CC) $(CFLAGS) $(OMPFLAGS) -c -o $@ main.c

omp/sieve_omp.o: omp/sieve_omp.c sieve.h
	$(CC) $(CFLAGS) $(OMPFLAGS) -I. -c -o $@ omp/sieve_omp.c

omp/primes_omp: omp/main_omp.o omp/sieve_omp.o
	$(CC) $(CFLAGS) $(OMPFLAGS) -o $@ omp/main_omp.o omp/sieve_omp.o $(LDLIBS)

tests/unit_test_omp: tests/unit_test.c tests/ref.h omp/sieve_omp.o sieve.h
	$(CC) $(CFLAGS) $(OMPFLAGS) -I. -o $@ tests/unit_test.c omp/sieve_omp.o $(LDLIBS)

# Micro-benchmark (bench/README.md): 64-bit vs 128-bit modulo, as needed to
# locate each base prime's first multiple in a window with a 128-bit origin.
bench: bench/modbench
	./bench/modbench

bench/modbench: bench/modbench.c
	$(CC) $(CFLAGS) -o $@ bench/modbench.c

# Fast tests: unit tests + command-line tests.
test: primes tests/unit_test tests/refprimes
	./tests/unit_test
	./test.sh

# Adds pi(10^9) and pi(10^10) (about a minute in total).
test-long: primes tests/refprimes
	./test.sh --long

# The same tests against the OpenMP version: unit tests with one thread and
# with the default number, then the command-line tests.
test-omp: omp/primes_omp tests/unit_test_omp tests/refprimes
	OMP_NUM_THREADS=1 ./tests/unit_test_omp
	./tests/unit_test_omp
	BIN=./omp/primes_omp ./test.sh

clean:
	rm -f primes *.o tests/unit_test tests/refprimes \
	      omp/primes_omp omp/*.o tests/unit_test_omp bench/modbench
