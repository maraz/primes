#!/usr/bin/env bash
# Command-line tests for ./primes.   Usage: ./test.sh [--long]
# BIN=path/to/binary ./test.sh tests another build (e.g. ./omp/primes_omp).
set -u
cd "$(dirname "$0")"

BIN=${BIN:-./primes}
HAS_J=0                                 # -j exists only in the OpenMP build
"$BIN" -h 2>/dev/null | grep -q -- '-j T' && HAS_J=1
REF=./tests/refprimes
LONG=0
[[ ${1:-} == --long ]] && LONG=1

pass=0
fail=0
ok()  { printf '  PASS  %s\n' "$*"; pass=$((pass + 1)); }
bad() { printf '  FAIL  %s\n' "$*"; fail=$((fail + 1)); }

# field LABEL ARGS... : the number after "LABEL :" in the report, without commas
field() {
    local label=$1; shift
    "$BIN" "$@" | sed -n "s/^  $label *: \([0-9,]*\).*/\1/p" | tr -d ,
}

# check_run PI TWINS GAP GAP_LO ARGS... : one run of primes ARGS, which must report
#   "Primes found" = PI and "Twin prime pairs" = TWINS (TWINS = - skips this), and
#   "Largest gap" = GAP, first occurring after the prime GAP_LO
#   (GAP = none and GAP_LO = - when the range holds fewer than two primes).
check_run() {
    local want_pi=$1 want_tw=$2 want_gap=$3 want_lo=$4; shift 4
    local out t0 t1 got_pi got_tw gap_line got_gap got_lo msg
    t0=$(date +%s.%N)
    out=$("$BIN" "$@")
    t1=$(date +%s.%N)
    got_pi=$(sed -n 's/^  Primes found *: \([0-9,]*\).*/\1/p' <<<"$out" | tr -d ,)
    got_tw=$(sed -n 's/^  Twin prime pairs *: \([0-9,]*\).*/\1/p' <<<"$out" | tr -d ,)
    gap_line=$(sed -n 's/^  Largest gap *: //p' <<<"$out" | tr -d ,)
    got_gap=${gap_line%% *}
    got_lo=$(sed -n 's/.*primes \([0-9]*\) and.*/\1/p' <<<"$gap_line")
    [[ $got_gap == none ]] && got_lo=-
    [[ $want_tw == - ]] && got_tw=-
    msg=$(printf '%-30s -> %10s primes %9s twins, max gap %4s after %-10s (%.2f s)' \
          "primes $*" "$want_pi" "$want_tw" "$want_gap" "$want_lo" "$(echo "$t1 - $t0" | bc)")
    if [[ $got_pi == "$want_pi" && $got_tw == "$want_tw" &&
          $got_gap == "$want_gap" && $got_lo == "$want_lo" ]]; then
        ok "$msg"
    else
        bad "$msg  got $got_pi primes, $got_tw twins, gap $got_gap after $got_lo"
    fi
}

# check_twin_list DESC LO HI [-t] : `primes -t` must list exactly the reference twin pairs
check_twin_list() {
    local desc=$1 lo=$2 hi=$3; shift 3
    local n
    if diff <("$BIN" -t -s "$lo" "$hi" | grep -E '^[0-9]+ [0-9]+$') \
            <("$REF" "$@" -2 "$lo" "$hi") >/dev/null; then
        n=$("$REF" "$@" -2 "$lo" "$hi" | wc -l)
        ok "$(printf '%-50s %6d pairs identical' "$desc" "$n")"
    else
        bad "$desc: twin listings differ"
    fi
}

# check_list DESC LO HI [-t] : `primes -l` must list exactly the reference primes
check_list() {
    local desc=$1 lo=$2 hi=$3; shift 3
    local n
    if diff <("$BIN" -l -s "$lo" "$hi" | grep -E '^[0-9]+$') \
            <("$REF" "$@" "$lo" "$hi") >/dev/null; then
        n=$("$REF" "$@" "$lo" "$hi" | wc -l)
        ok "$(printf '%-50s %6d primes identical' "$desc" "$n")"
    else
        bad "$desc: listings differ"
    fi
}

# expect_reject DESC ARGS... : must exit with status 2 and print an error
expect_reject() {
    local desc=$1; shift
    local err st
    err=$("$BIN" "$@" 2>&1 >/dev/null)
    st=$?
    err=${err%%$'\n'*}
    if [[ $st -eq 2 && -n $err ]]; then
        ok "$(printf '%-28s exit 2: %s' "$desc" "$err")"
    else
        bad "$desc: exit $st"
    fi
}

echo "Known pi(N), twin pairs pi2(N) and maximal prime gaps (OEIS A000720, A007508, A005250/A002386)"
check_run 0          0         none -           1
check_run 1          0         none -           2
check_run 2          0         1    2           3
check_run 4          2         2    3           10
check_run 25         8         8    89          100
check_run 168        35        20   887         1000
check_run 1229       205       36   9551        1e4
check_run 9592       1224      72   31397       1e5
check_run 78498      8169      114  492113      1e6
check_run 664579     58980     154  4652353     1e7
check_run 5761455    440312    220  47326693    1e8
check_run 203280221  -         336  3842610773  4294967296      # 2^32: 32-bit boundary
if (( LONG )); then
    check_run 50847534   3424506   282  436273009   1e9
    check_run 455052511  27412679  354  4302407359  1e10
fi

echo
echo "Windows (-s START): counts = pi(N) - pi(START - 1); a twin pair counts only if both members are inside"
check_run 586081     50811     154  4652353     -s 1000001 1e7     # 10^6 < x <= 10^7
check_run 5096876    381332    220  47326693    -s 10000001 1e8    # 10^7 < x <= 10^8
check_run 2          1         2    5           -s 4 7             # (5, 7) inside
check_run 1          0         none -           -s 6 7             # (5, 7) cut by START
check_run 1          0         none -           -s 18446744073709551557 18446744073709551557   # 2^64-59 is prime
check_run 0          0         none -           -s 18446744073709551615 18446744073709551615   # 2^64-1 is not
if (( LONG )); then
    check_run 404204977  23988173  354  4302407359  -s 1000000001 1e10  # 10^9 < x <= 10^10
fi

echo
echo "Listings (-l) vs independent reference"
check_list "1..10,000 vs trial division"           1 10000 -t
check_list "2^32-1000 .. 2^32+1000 vs Miller-Rabin" 4294966296 4294968296
check_list "10^18 .. 10^18+10^5 vs Miller-Rabin"    1000000000000000000 1000000000000100000
check_list "2^64-1000 .. 2^64-1 vs Miller-Rabin"    18446744073709550616 18446744073709551615

largest=$(field "Largest prime" -s 18446744073709550616 18446744073709551615)
if [[ $largest == 18446744073709551557 ]]; then
    ok "largest prime below 2^64 is 2^64-59 = 18446744073709551557"
else
    bad "largest prime below 2^64: got '$largest'"
fi

echo
echo "Twin pair listings (-t) vs independent reference"
check_twin_list "1..10,000 vs trial division"              1 10000 -t
check_twin_list "2^32-10^4 .. 2^32+10^4 vs Miller-Rabin"   4294957296 4294977296
check_twin_list "10^18 .. 10^18+10^5 vs Miller-Rabin"      1000000000000000000 1000000000000100000
check_twin_list "2^64-10^4 .. 2^64-1 vs Miller-Rabin"      18446744073709541616 18446744073709551615

if (( HAS_J )); then
    echo
    echo "Threads (-j, OpenMP build): the same results for any number of threads"
    for j in 1 2 3 7; do
        check_run 5761455    440312    220  47326693    -j $j 1e8
    done
    check_run 5096876    381332    220  47326693    -j 5 -s 10000001 1e8
    check_run 203280221  -         336  3842610773  -j 4 4294967296
fi

echo
echo "Invalid input is rejected"
expect_reject "no arguments"
expect_reject "two limits"               10 20
expect_reject "letters"                  abc
expect_reject "trailing garbage"         12abc
expect_reject "negative (as option)"     -5
expect_reject "negative (after --)"      -- -5
expect_reject "leading +"                +5
expect_reject "leading space"            " 5"
expect_reject "empty string"             ""
expect_reject "decimal exponent"         1.5e6
expect_reject "missing exponent"         1e
expect_reject "2^64 (too large)"         18446744073709551616
expect_reject "1e20 (too large)"         1e20
expect_reject "zero"                     0
expect_reject "START > N"                -s 10 5
expect_reject "START = 0"                -s 0 10
expect_reject "10^12 without -f"         1e12
expect_reject "-l with -t"               -l -t 100
if (( HAS_J )); then
    expect_reject "-j 0"                 -j 0 100
    expect_reject "-j too many"          -j 1025 100
    expect_reject "-j letters"           -j abc 100
    expect_reject "-j without a value"   -j
else
    expect_reject "-j (serial build)"    -j 2 100
fi

echo
echo "$pass passed, $fail failed"
(( fail == 0 ))
