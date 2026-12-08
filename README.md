# primes
Program to explore the distribution of prime numbers (64-bit arithmetic, applying the 'segmented' Sieve of Eratosthenes [*])

Computes the number of primes up to a limit, the numbers of 'twin primes', as well as the max. 'distance' between
successive primes. Also computes known approximations of the counts of primes
and twin primes.

[*] cf. https://en.wikipedia.org/wiki/Sieve_of_Eratosthenes#Segmented_sieve

License: 3-clause BSD.

A multi-threaded (OpenMP) version is in [omp/](omp/README.md): `make omp` builds `omp/primes_omp`
(option `-j T` sets the number of threads).

----

Indicative output (primes up to 2e12):   
```
$ ./primes -f 2e12

Sieve of Eratosthenes (segmented, 64-bit)
  Range            : 1 .. 2,000,000,000,000
  Integers checked : 2,000,000,000,000
  Primes found     : 73,301,896,139  (3.6651 %)
  Composites       : 1,926,698,103,860  (96.3349 %)
  Neither          : 1  (the number 1)
  Smallest prime   : 2
  Largest prime    : 1,999,999,999,981
  Largest gap      : 602  (between consecutive primes 1,968,188,556,461 and 1,968,188,557,063)
  Average gap      : 27.28  (largest = 22.06 x average)
  Twin prime pairs : 3,552,770,943  (0.1776 % of integers checked)
  Primes in pairs  : 7,105,541,885  (9.6935 % of the primes)
  Smallest pair    : 3 and 5
  Largest pair     : 1,999,999,999,847 and 1,999,999,999,849
  Twin estimate    : 3,552,817,064.54  (Hardy-Littlewood; found / estimate = 1.0000)
  Sieve time       : 1648.1 s  (27m 28s)

Distribution  (pi(x) = primes <= x; Prime Number Theorem: pi(x) ~ x/ln x;
               max gap = largest gap between consecutive primes <= x)
                   x           pi(x)   % of x             x/ln x  pi(x)/(x/ln x)  max gap
                  10               4  40.0000               4.34          0.9210        2
                 100              25  25.0000              21.71          1.1513        8
               1,000             168  16.8000             144.76          1.1605       20
              10,000           1,229  12.2900           1,085.74          1.1320       36
             100,000           9,592   9.5920           8,685.89          1.1043       72
           1,000,000          78,498   7.8498          72,382.41          1.0845      114
          10,000,000         664,579   6.6458         620,420.69          1.0712      154
         100,000,000       5,761,455   5.7615       5,428,681.02          1.0613      220
       1,000,000,000      50,847,534   5.0848      48,254,942.43          1.0537      282
      10,000,000,000     455,052,511   4.5505     434,294,481.90          1.0478      354
     100,000,000,000   4,118,054,813   4.1181   3,948,131,653.67          1.0430      464
   1,000,000,000,000  37,607,912,018   3.7608  36,191,206,825.27          1.0391      540
   2,000,000,000,000  73,301,896,139   3.6651  70,611,075,992.23          1.0381      602

Twin primes  (pi2(x) = twin pairs (p, p+2) with p+2 <= x; Hardy-Littlewood:
               pi2(x) ~ 2 C2 * integral from 2 to x of dt/(ln t)^2, C2 = 0.6601618...)
                   x         pi2(x)   % of x          estimate  pi2(x)/estimate
                  10              2  20.0000              4.84           0.4135
                 100              8   8.0000             13.54           0.5910
               1,000             35   3.5000             45.80           0.7643
              10,000            205   2.0500            214.21           0.9570
             100,000          1,224   1.2240          1,248.71           0.9802
           1,000,000          8,169   0.8169          8,248.03           0.9904
          10,000,000         58,980   0.5898         58,753.82           1.0038
         100,000,000        440,312   0.4403        440,367.79           0.9999
       1,000,000,000      3,424,506   0.3425      3,425,308.16           0.9998
      10,000,000,000     27,412,679   0.2741     27,411,416.53           1.0000
     100,000,000,000    224,376,048   0.2244    224,368,864.68           1.0000
   1,000,000,000,000  1,870,585,220   0.1871  1,870,559,866.83           1.0000
   2,000,000,000,000  3,552,770,943   0.1776  3,552,817,064.54           1.0000
```

----

Manolis Marazakis (maraz@ics.forth.gr) -- Dec. 8, 2026

