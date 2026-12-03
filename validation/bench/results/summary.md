Totals (CPU seconds; wall and peak memory beside)

| campaign | stage | calls | original CPU | how | mr_fast exact, 1 thread | mr_fast default, 1 thread | default, 4 threads: CPU / wall | ratio (original / default, 1 thread) | peak memory: original / mr_fast |
|---|---|---|---|---|---|---|---|---|---|
| traits | clumping (ld_clump_local, full panel) | 10 traits | 36.1 | measured | 10.2 (wall 37.1) | 10.2 (wall 10.3) | 15.5 / 5.97 | 3.55 | 455 MB / 664 MB |
| traits | harmonise_data | 90 pairs | 2.22 | measured | 0.66 (wall 0.71) | 0.77 (wall 0.82) | 0.78 / 0.82 | 2.88 | 81.1 MB / 9.82 MB |
| traits | mr(), 17 methods | 90 pairs | 2,059 | measured | 263 (wall 266) | 260 (wall 262) | 278 / 102 | 7.91 | 226 MB / 31.8 MB |
| traits | sensitivity analyses and Steiger | 90 pairs, 5 calls each | 38.2 | measured | 9.48 (wall 9.67) | 10.0 (wall 10.1) | 11.1 / 7.86 | 3.82 | 226 MB / 34.1 MB |
| traits | MR-PRESSO, pairs of at most 500 instruments | 72 pairs | 29,535 | measured on 24 of 72 pairs (9845 s), the other 48 from the mean of the measured pairs of the same exposure | 19.8 (wall 20.0) | 19.5 (wall 19.7) | 27.1 / 9.12 | 1,514 | 171 MB / 13.0 MB |
| genes | clumping (ld_clump, 4,564 genes) | 4,564 ids (original: in 3 calls; mr_fast: 1 call) | 441 | measured | 1.55 (wall 1.59) | 1.58 (wall 1.59) | 1.76 / 0.87 | 279 | 176 MB / 287 MB |
| genes | harmonise_data | 220 tables, 40,221 pairs | 236 | measured | 1.99 (wall 2.07) | 11.5 (wall 11.9) | 15.3 / 5.22 | 20.5 | 82.4 MB / 10.8 MB |
| genes | mr(), default methods (chromosomes 1 to 18) | 180 tables | 7,601 | measured | 173 (wall 175) | 176 (wall 179) | 181 / 51.9 | 43.1 | 148 MB / 7.41 MB |
| genes | mr(), 17 methods (chromosomes 19 to 22) | 40 tables | 2,143 | measured | 49.3 (wall 49.8) | 50.2 (wall 50.9) | 51.8 / 15.8 | 42.7 | 147 MB / 7.44 MB |
| genes | sensitivity analyses and Steiger | 220 tables, 5 calls each | 369 | measured | 4.88 (wall 5.05) | 6.78 (wall 7.01) | 7.76 / 3.65 | 54.5 | 190 MB / 11.6 MB |
| genes | MR-PRESSO (chromosomes 19 to 22) | 80 pairs of 4 or more instruments (original: 80 calls; mr_fast: the 40 tables) | 396 | measured | 0.18 (wall 0.20) | 0.25 (wall 0.27) | 0.34 / 0.23 | 1,586 | 190 MB / 7.24 MB |
| traits | all stages |  | 31,670 | sum of the stages, of which 19690 s are estimated (MR-PRESSO) | 303 (wall 333) | 301 (wall 303) | 332 / 126 | 105 | 455 MB / 664 MB |
| traits without MR-PRESSO | all stages |  | 2,135 | sum of the stages, all measured | 284 (wall 313) | 281 (wall 284) | 305 / 117 | 7.59 | 455 MB / 664 MB |
| genes | all stages |  | 11,187 | sum of the stages, all measured | 231 (wall 234) | 247 (wall 250) | 258 / 77.6 | 45.4 | 190 MB / 287 MB |
| both campaigns | all stages |  | 42,858 | sum of the stages, of which 19690 s are estimated (MR-PRESSO) | 534 (wall 567) | 547 (wall 554) | 590 / 203 | 78.3 | 455 MB / 664 MB |

Hard cases

| case | program | CPU s | wall s | peak MB | note |
|---|---|---|---|---|---|
| MR-PRESSO, pair of 430 rows (423 kept), GCST90029026_GCST90029007 | original | 517.90 | 522.22 | 169 |  |
| MR-PRESSO, pair of 430 rows (423 kept), GCST90029026_GCST90029007 | mr_fast exact, 1 thread | 0.41 | 0.41 | 11 |  |
| MR-PRESSO, pair of 430 rows (423 kept), GCST90029026_GCST90029007 | mr_fast default, 1 thread | 0.38 | 0.38 | 12 |  |
| MR-PRESSO, pair of 430 rows (423 kept), GCST90029026_GCST90029007 | mr_fast default, 4 threads | 0.61 | 0.21 | 13 |  |
| MR-PRESSO, pair of 835 instruments, GCST90029008_GCST90029021 | original | 1098.87 | 1109.14 | 220 | run once; the validation campaign never ran it |
| MR-PRESSO, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast exact, 1 thread | 1.64 | 1.65 | 19 |  |
| MR-PRESSO, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast default, 1 thread | 1.63 | 1.65 | 20 |  |
| MR-PRESSO, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast exact, 4 threads | 2.57 | 0.82 | 19 |  |
| MR-PRESSO, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast default, 4 threads | 2.45 | 0.76 | 20 |  |
| MR-PRESSO, the 18 pairs of 588 to 835 instruments | original |  |  |  | one of the 18 run (the row above) |
| MR-PRESSO, the 18 pairs of 588 to 835 instruments | mr_fast exact, 1 thread | 18.65 | 18.87 | 19 |  |
| MR-PRESSO, the 18 pairs of 588 to 835 instruments | mr_fast default, 1 thread | 18.82 | 19.00 | 20 |  |
| MR-PRESSO, the 18 pairs of 588 to 835 instruments | mr_fast default, 4 threads | 25.64 | 7.95 | 21 |  |
| mr(), 17 methods, pair of 835 instruments, GCST90029008_GCST90029021 | original | 50.63 | 50.76 | 188 |  |
| mr(), 17 methods, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast exact, 1 thread | 10.27 | 10.37 | 28 |  |
| mr(), 17 methods, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast default, 1 thread | 10.19 | 10.29 | 32 |  |
| mr(), 17 methods, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast exact, 4 threads | 11.37 | 3.99 | 63 |  |
| mr(), 17 methods, pair of 835 instruments, GCST90029008_GCST90029021 | mr_fast default, 4 threads | 11.23 | 3.93 | 63 |  |
| clumping one trait of 304,956 rows, panel of 8.5 million variants | original | 4.38 | 4.42 | 455 | peak memory: PLINK |
| clumping one trait of 304,956 rows, panel of 8.5 million variants | mr_fast exact, 1 thread | 1.59 | 1.61 | 663 |  |
| clumping one trait of 304,956 rows, panel of 8.5 million variants | mr_fast default, 1 thread | 1.57 | 1.59 | 664 |  |
| clumping one trait of 304,956 rows, panel of 8.5 million variants | mr_fast exact, 4 threads | 2.07 | 1.01 | 663 |  |
| clumping one trait of 304,956 rows, panel of 8.5 million variants | mr_fast default, 4 threads | 2.28 | 1.15 | 664 |  |
| clumping the gene table: 4,564 ids, 709,545 rows | original | 441.14 | 448.39 | 176 | three calls, one PLINK run per id |
| clumping the gene table: 4,564 ids, 709,545 rows | mr_fast exact, 1 thread | 1.55 | 1.59 | 464 |  |
| clumping the gene table: 4,564 ids, 709,545 rows | mr_fast default, 1 thread | 1.58 | 1.59 | 287 |  |
| clumping the gene table: 4,564 ids, 709,545 rows | mr_fast exact, 4 threads | 1.52 | 0.95 | 476 |  |
| clumping the gene table: 4,564 ids, 709,545 rows | mr_fast default, 4 threads | 1.76 | 0.87 | 304 |  |

Scaling

| series | size | program | CPU s | wall s | peak MB | note |
|---|---|---|---|---|---|---|
| instruments:mr_all | 4 | original | 5.017 | 5.031 | 136 |  |
| instruments:mr_all | 4 | mr_fast exact, 1 thread | 0.150 | 0.152 | 7 |  |
| instruments:mr_all | 4 | mr_fast default, 1 thread | 0.146 | 0.147 | 7 |  |
| instruments:mr_all | 4 | mr_fast exact, 4 threads | 0.201 | 0.069 | 7 |  |
| instruments:mr_all | 4 | mr_fast default, 4 threads | 0.222 | 0.072 | 7 |  |
| instruments:mr_all | 10 | original | 5.556 | 5.572 | 138 |  |
| instruments:mr_all | 10 | mr_fast exact, 1 thread | 0.198 | 0.200 | 7 |  |
| instruments:mr_all | 10 | mr_fast default, 1 thread | 0.192 | 0.219 | 7 |  |
| instruments:mr_all | 10 | mr_fast exact, 4 threads | 0.196 | 0.069 | 7 |  |
| instruments:mr_all | 10 | mr_fast default, 4 threads | 0.219 | 0.077 | 7 |  |
| instruments:mr_all | 30 | original | 5.394 | 5.397 | 140 |  |
| instruments:mr_all | 30 | mr_fast exact, 1 thread | 0.195 | 0.198 | 7 |  |
| instruments:mr_all | 30 | mr_fast default, 1 thread | 0.198 | 0.202 | 7 |  |
| instruments:mr_all | 30 | mr_fast exact, 4 threads | 0.223 | 0.070 | 7 |  |
| instruments:mr_all | 30 | mr_fast default, 4 threads | 0.250 | 0.077 | 7 |  |
| instruments:mr_all | 100 | original | 5.609 | 5.626 | 149 |  |
| instruments:mr_all | 100 | mr_fast exact, 1 thread | 0.448 | 0.458 | 7 |  |
| instruments:mr_all | 100 | mr_fast default, 1 thread | 0.481 | 0.485 | 7 |  |
| instruments:mr_all | 100 | mr_fast exact, 4 threads | 0.521 | 0.179 | 10 |  |
| instruments:mr_all | 100 | mr_fast default, 4 threads | 0.526 | 0.203 | 11 |  |
| instruments:mr_all | 300 | original | 12.918 | 13.198 | 176 |  |
| instruments:mr_all | 300 | mr_fast exact, 1 thread | 1.381 | 1.391 | 12 |  |
| instruments:mr_all | 300 | mr_fast default, 1 thread | 1.396 | 1.408 | 12 |  |
| instruments:mr_all | 300 | mr_fast exact, 4 threads | 1.582 | 0.476 | 24 |  |
| instruments:mr_all | 300 | mr_fast default, 4 threads | 1.671 | 0.520 | 24 |  |
| instruments:mr_all | 835 | original | 50.631 | 50.764 | 188 |  |
| instruments:mr_all | 835 | mr_fast exact, 1 thread | 10.267 | 10.366 | 28 |  |
| instruments:mr_all | 835 | mr_fast default, 1 thread | 10.189 | 10.286 | 32 |  |
| instruments:mr_all | 835 | mr_fast exact, 4 threads | 11.369 | 3.994 | 63 |  |
| instruments:mr_all | 835 | mr_fast default, 4 threads | 11.229 | 3.932 | 63 |  |
| instruments:mr_default | 4 | original | 2.563 | 2.568 | 138 |  |
| instruments:mr_default | 4 | mr_fast exact, 1 thread | 0.079 | 0.079 | 7 |  |
| instruments:mr_default | 4 | mr_fast default, 1 thread | 0.078 | 0.078 | 7 |  |
| instruments:mr_default | 4 | mr_fast exact, 4 threads | 0.081 | 0.044 | 7 |  |
| instruments:mr_default | 4 | mr_fast default, 4 threads | 0.121 | 0.073 | 7 |  |
| instruments:mr_default | 10 | original | 2.717 | 2.721 | 139 |  |
| instruments:mr_default | 10 | mr_fast exact, 1 thread | 0.077 | 0.078 | 7 |  |
| instruments:mr_default | 10 | mr_fast default, 1 thread | 0.081 | 0.082 | 7 |  |
| instruments:mr_default | 10 | mr_fast exact, 4 threads | 0.083 | 0.045 | 7 |  |
| instruments:mr_default | 10 | mr_fast default, 4 threads | 0.083 | 0.044 | 7 |  |
| instruments:mr_default | 30 | original | 2.624 | 2.625 | 141 |  |
| instruments:mr_default | 30 | mr_fast exact, 1 thread | 0.089 | 0.089 | 7 |  |
| instruments:mr_default | 30 | mr_fast default, 1 thread | 0.091 | 0.092 | 7 |  |
| instruments:mr_default | 30 | mr_fast exact, 4 threads | 0.110 | 0.066 | 7 |  |
| instruments:mr_default | 30 | mr_fast default, 4 threads | 0.124 | 0.073 | 7 |  |
| instruments:mr_default | 100 | original | 2.818 | 2.820 | 153 |  |
| instruments:mr_default | 100 | mr_fast exact, 1 thread | 0.151 | 0.152 | 7 |  |
| instruments:mr_default | 100 | mr_fast default, 1 thread | 0.149 | 0.152 | 7 |  |
| instruments:mr_default | 100 | mr_fast exact, 4 threads | 0.187 | 0.095 | 10 |  |
| instruments:mr_default | 100 | mr_fast default, 4 threads | 0.164 | 0.090 | 10 |  |
| instruments:mr_default | 300 | original | 3.949 | 3.976 | 176 |  |
| instruments:mr_default | 300 | mr_fast exact, 1 thread | 0.270 | 0.273 | 12 |  |
| instruments:mr_default | 300 | mr_fast default, 1 thread | 0.293 | 0.294 | 12 |  |
| instruments:mr_default | 300 | mr_fast exact, 4 threads | 0.337 | 0.155 | 21 |  |
| instruments:mr_default | 300 | mr_fast default, 4 threads | 0.342 | 0.206 | 22 |  |
| instruments:mr_default | 835 | original | 3.781 | 3.812 | 201 |  |
| instruments:mr_default | 835 | mr_fast exact, 1 thread | 0.605 | 0.610 | 25 |  |
| instruments:mr_default | 835 | mr_fast default, 1 thread | 0.597 | 0.618 | 27 |  |
| instruments:mr_default | 835 | mr_fast exact, 4 threads | 0.631 | 0.296 | 51 |  |
| instruments:mr_default | 835 | mr_fast default, 4 threads | 0.618 | 0.298 | 54 |  |
| instruments:presso | 4 | original | 2.913 | 2.918 | 138 |  |
| instruments:presso | 4 | mr_fast exact, 1 thread | 0.003 | 0.003 | 7 |  |
| instruments:presso | 4 | mr_fast default, 1 thread | 0.004 | 0.004 | 7 |  |
| instruments:presso | 4 | mr_fast exact, 4 threads | 0.004 | 0.004 | 7 |  |
| instruments:presso | 4 | mr_fast default, 4 threads | 0.004 | 0.005 | 7 |  |
| instruments:presso | 10 | original | 8.475 | 8.483 | 139 |  |
| instruments:presso | 10 | mr_fast exact, 1 thread | 0.005 | 0.005 | 7 |  |
| instruments:presso | 10 | mr_fast default, 1 thread | 0.006 | 0.006 | 7 |  |
| instruments:presso | 10 | mr_fast exact, 4 threads | 0.006 | 0.007 | 7 |  |
| instruments:presso | 10 | mr_fast default, 4 threads | 0.005 | 0.006 | 7 |  |
| instruments:presso | 30 | original | 23.312 | 23.401 | 141 |  |
| instruments:presso | 30 | mr_fast exact, 1 thread | 0.005 | 0.005 | 7 |  |
| instruments:presso | 30 | mr_fast default, 1 thread | 0.005 | 0.005 | 7 |  |
| instruments:presso | 30 | mr_fast exact, 4 threads | 0.005 | 0.005 | 7 |  |
| instruments:presso | 30 | mr_fast default, 4 threads | 0.005 | 0.006 | 7 |  |
| instruments:presso | 100 | original | 95.061 | 95.514 | 152 |  |
| instruments:presso | 100 | mr_fast exact, 1 thread | 0.045 | 0.046 | 7 |  |
| instruments:presso | 100 | mr_fast default, 1 thread | 0.044 | 0.044 | 7 |  |
| instruments:presso | 100 | mr_fast exact, 4 threads | 0.072 | 0.030 | 7 |  |
| instruments:presso | 100 | mr_fast default, 4 threads | 0.070 | 0.028 | 7 |  |
| instruments:presso | 300 | original | 422.714 | 426.710 | 176 |  |
| instruments:presso | 300 | mr_fast exact, 1 thread | 0.264 | 0.271 | 9 |  |
| instruments:presso | 300 | mr_fast default, 1 thread | 0.251 | 0.261 | 10 |  |
| instruments:presso | 300 | mr_fast exact, 4 threads | 0.346 | 0.120 | 9 |  |
| instruments:presso | 300 | mr_fast default, 4 threads | 0.380 | 0.133 | 10 |  |
| instruments:presso | 835 | original | 1098.868 | 1109.144 | 220 |  |
| instruments:presso | 835 | mr_fast exact, 1 thread | 1.643 | 1.652 | 19 |  |
| instruments:presso | 835 | mr_fast default, 1 thread | 1.634 | 1.647 | 20 |  |
| instruments:presso | 835 | mr_fast exact, 4 threads | 2.567 | 0.822 | 19 |  |
| instruments:presso | 835 | mr_fast default, 4 threads | 2.452 | 0.759 | 20 |  |
| pairs:mr_default | 113 | original | 18.687 | 18.900 | 139 | sum of 1 calls, one per table |
| pairs:mr_default | 113 | mr_fast exact, 1 thread | 0.447 | 0.454 | 9 | one call on one table |
| pairs:mr_default | 113 | mr_fast default, 1 thread | 0.459 | 0.460 | 7 | one call on one table |
| pairs:mr_default | 113 | mr_fast exact, 4 threads | 0.451 | 0.136 | 10 | one call on one table |
| pairs:mr_default | 113 | mr_fast default, 4 threads | 0.430 | 0.147 | 7 | one call on one table |
| pairs:mr_default | 1099 | original | 223.005 | 225.049 | 146 | sum of 7 calls, one per table |
| pairs:mr_default | 1099 | mr_fast exact, 1 thread | 5.194 | 5.245 | 29 | one call on one table |
| pairs:mr_default | 1099 | mr_fast default, 1 thread | 5.137 | 5.180 | 13 | one call on one table |
| pairs:mr_default | 1099 | mr_fast exact, 4 threads | 5.220 | 1.486 | 33 | one call on one table |
| pairs:mr_default | 1099 | mr_fast default, 4 threads | 5.116 | 1.317 | 14 | one call on one table |
| pairs:mr_default | 10198 | original | 2338.211 | 2361.357 | 147 | sum of 56 calls, one per table |
| pairs:mr_default | 10198 | mr_fast exact, 1 thread | 56.410 | 57.088 | 220 | one call on one table |
| pairs:mr_default | 10198 | mr_fast default, 1 thread | 56.278 | 56.843 | 78 | one call on one table |
| pairs:mr_default | 10198 | mr_fast exact, 4 threads | 57.577 | 16.809 | 227 | one call on one table |
| pairs:mr_default | 10198 | mr_fast default, 4 threads | 55.920 | 14.279 | 81 | one call on one table |
| pairs:mr_default | 40221 | original | 8685.272 | 8772.329 | 148 | sum of 220 calls, one per table |
| pairs:mr_default | 40221 | mr_fast exact, 1 thread | 201.804 | 204.286 | 855 | one call on one table |
| pairs:mr_default | 40221 | mr_fast default, 1 thread | 201.197 | 203.012 | 292 | one call on one table |
| pairs:mr_default | 40221 | mr_fast exact, 4 threads | 219.794 | 64.545 | 862 | one call on one table |
| pairs:mr_default | 40221 | mr_fast default, 4 threads | 213.901 | 54.724 | 296 | one call on one table |
| ids:clump | 1 | original | 0.561 | 3.382 | 110 |  |
| ids:clump | 1 | mr_fast exact, 1 thread | 0.038 | 0.039 | 20 |  |
| ids:clump | 1 | mr_fast default, 1 thread | 0.030 | 0.032 | 20 |  |
| ids:clump | 1 | mr_fast exact, 4 threads | 0.042 | 0.020 | 20 |  |
| ids:clump | 1 | mr_fast default, 4 threads | 0.042 | 0.020 | 20 |  |
| ids:clump | 10 | original | 1.313 | 1.322 | 110 |  |
| ids:clump | 10 | mr_fast exact, 1 thread | 0.035 | 0.035 | 22 |  |
| ids:clump | 10 | mr_fast default, 1 thread | 0.032 | 0.033 | 20 |  |
| ids:clump | 10 | mr_fast exact, 4 threads | 0.036 | 0.020 | 22 |  |
| ids:clump | 10 | mr_fast default, 4 threads | 0.042 | 0.020 | 21 |  |
| ids:clump | 100 | original | 9.490 | 9.582 | 113 |  |
| ids:clump | 100 | mr_fast exact, 1 thread | 0.061 | 0.062 | 32 |  |
| ids:clump | 100 | mr_fast default, 1 thread | 0.064 | 0.065 | 27 |  |
| ids:clump | 100 | mr_fast exact, 4 threads | 0.088 | 0.038 | 34 |  |
| ids:clump | 100 | mr_fast default, 4 threads | 0.101 | 0.041 | 29 |  |
| ids:clump | 1000 | original | 95.199 | 96.688 | 168 |  |
| ids:clump | 1000 | mr_fast exact, 1 thread | 0.378 | 0.388 | 132 |  |
| ids:clump | 1000 | mr_fast default, 1 thread | 0.423 | 0.431 | 88 |  |
| ids:clump | 1000 | mr_fast exact, 4 threads | 0.400 | 0.242 | 137 |  |
| ids:clump | 1000 | mr_fast default, 4 threads | 0.443 | 0.207 | 98 |  |
| ids:clump | 4564 | original | 441.144 | 448.395 | 176 | sum of 3 calls |
| ids:clump | 4564 | mr_fast exact, 1 thread | 1.551 | 1.592 | 464 |  |
| ids:clump | 4564 | mr_fast default, 1 thread | 1.583 | 1.589 | 287 |  |
| ids:clump | 4564 | mr_fast exact, 4 threads | 1.518 | 0.949 | 476 |  |
| ids:clump | 4564 | mr_fast default, 4 threads | 1.763 | 0.874 | 304 |  |
| instruments:mr_all | 10 | Genal | 0.652 | 0.653 | 208 | not a port: other methods and numbers |
| instruments:mr_all | 100 | Genal | 0.963 | 0.979 | 210 | not a port: other methods and numbers |
| instruments:mr_all | 30 | Genal | 0.706 | 0.712 | 210 | not a port: other methods and numbers |
| instruments:mr_all | 300 | Genal | 1.296 | 1.309 | 210 | not a port: other methods and numbers |
| instruments:mr_all | 4 | Genal | 0.623 | 0.626 | 210 | not a port: other methods and numbers |
| instruments:mr_all | 835 | Genal | 2.599 | 2.633 | 214 | not a port: other methods and numbers |
| instruments:mr_default | 10 | Genal | 0.697 | 0.705 | 208 | not a port: other methods and numbers |
| instruments:mr_default | 100 | Genal | 0.856 | 0.859 | 210 | not a port: other methods and numbers |
| instruments:mr_default | 30 | Genal | 0.686 | 0.698 | 210 | not a port: other methods and numbers |
| instruments:mr_default | 300 | Genal | 1.293 | 1.305 | 210 | not a port: other methods and numbers |
| instruments:mr_default | 4 | Genal | 0.731 | 0.734 | 210 | not a port: other methods and numbers |
| instruments:mr_default | 835 | Genal | 2.366 | 2.393 | 214 | not a port: other methods and numbers |
| instruments:presso | 10 | Genal | 0.036 | 0.036 | 207 | not a port: other methods and numbers |
| instruments:presso | 100 | Genal | 0.039 | 0.039 | 209 | not a port: other methods and numbers |
| instruments:presso | 30 | Genal | 0.024 | 0.024 | 209 | not a port: other methods and numbers |
| instruments:presso | 300 | Genal | 0.047 | 0.047 | 209 | not a port: other methods and numbers |
| instruments:presso | 4 | Genal | 0.022 | 0.023 | 209 | not a port: other methods and numbers |
| instruments:presso | 835 | Genal | 0.077 | 0.077 | 211 | not a port: other methods and numbers |
| pairs:mr_default | 110 | Genal | 3.720 | 3.751 | 212 | not a port: other methods and numbers |
| pairs:mr_default | 1063 | Genal | 45.695 | 46.287 | 254 | not a port: other methods and numbers |
| pairs:mr_default | 9916 | Genal | 479.809 | 484.353 | 629 | not a port: other methods and numbers |
| pairs:mr_default | 39151 | Genal | 1768.770 | 1785.979 | 1845 | not a port: other methods and numbers |

MR-PRESSO estimate: largest relative distance of a measured pair from the mean of its exposure 0.037
