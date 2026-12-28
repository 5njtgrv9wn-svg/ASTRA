# Timing, 23 Dec 2026

`bin/bench full 37 150 1000`: one full implicit iteration, single precision, median of 3 repeats, Apple M6, load average 7 to 10.

| Cells | CPU, all cores | GPU | Best mix (CPU share) | GPU against CPU |
|---|---|---|---|---|
| 36,864 | 33.7 ms (spread 22%) | 2.63 ms | 5.64 ms (8.3%) | 12.8 times |
| 147,456 | 76.2 ms | 10.23 ms | 10.04 ms (4.2%) | 7.4 times |
| 921,600 | 592.7 ms | 114.5 ms | 110.2 ms (5.2%) | 5.2 times |

The mix gains 2 to 4% at best, and `bench.cpp` states two simplifications that favour it. Production runs therefore use the
GPU only. The Mac was not idle, so CPU times may be pessimistic; the smallest box is the least reliable.
