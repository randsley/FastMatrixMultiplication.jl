
### A. normwise, Float64, N = 256, fastmul! (median / max over 10 seeds, eps)

| Scheme | ℓ | sharing | uniform [0,1] | uniform [−1,1] | normal |
| :--- | ---: | :---: | ---: | ---: | ---: |
| BLAS mul! | 0 |  | 1.4 / 1.41 | 0.151 / 0.153 | 0.152 / 0.152 |
| classical | 1 | no | 0.469 / 0.472 | 0.0799 / 0.0802 | 0.0797 / 0.0803 |
| classical | 1 | yes | 0.469 / 0.472 | 0.0799 / 0.0802 | 0.0797 / 0.0803 |
| classical | 2 | no | 0.421 / 0.424 | 0.0574 / 0.0576 | 0.0573 / 0.0575 |
| classical | 2 | yes | 0.421 / 0.424 | 0.0574 / 0.0576 | 0.0573 / 0.0575 |
| classical | 3 | no | 0.723 / 0.725 | 0.0811 / 0.0816 | 0.0807 / 0.081 |
| classical | 3 | yes | 0.723 / 0.725 | 0.0811 / 0.0816 | 0.0807 / 0.081 |
| Strassen | 1 | no | 2.2 / 2.25 | 0.312 / 0.315 | 0.318 / 0.321 |
| Strassen | 1 | yes | 2.2 / 2.25 | 0.312 / 0.315 | 0.318 / 0.321 |
| Strassen | 2 | no | 3.98 / 4.12 | 0.722 / 0.733 | 0.734 / 0.742 |
| Strassen | 2 | yes | 3.98 / 4.12 | 0.722 / 0.733 | 0.734 / 0.742 |
| Strassen | 3 | no | 9.64 / 10.1 | 2.05 / 2.11 | 2.07 / 2.1 |
| Strassen | 3 | yes | 9.64 / 10.1 | 2.05 / 2.11 | 2.07 / 2.1 |
| Strassen–Winograd | 1 | no | 0.563 / 0.571 | 0.547 / 0.556 | 0.555 / 0.569 |
| Strassen–Winograd | 1 | yes | 0.605 / 0.619 | 0.547 / 0.557 | 0.552 / 0.568 |
| Strassen–Winograd | 2 | no | 0.82 / 0.839 | 2.26 / 2.33 | 2.25 / 2.35 |
| Strassen–Winograd | 2 | yes | 0.879 / 0.912 | 2.24 / 2.34 | 2.23 / 2.32 |
| Strassen–Winograd | 3 | no | 2.94 / 3.26 | 10.8 / 12.6 | 10.6 / 11.9 |
| Strassen–Winograd | 3 | yes | 2.86 / 3.15 | 10.3 / 13.1 | 10.7 / 12.2 |
| DPS 4x4x4:48 rational | 1 | no | 2 / 2.02 | 0.349 / 0.351 | 0.354 / 0.358 |
| DPS 4x4x4:48 rational | 1 | yes | 1.95 / 1.96 | 0.323 / 0.33 | 0.328 / 0.331 |
| DPS 4x4x4:48 rational | 2 | no | 3.4 / 3.42 | 0.973 / 0.98 | 0.975 / 0.995 |
| DPS 4x4x4:48 rational | 2 | yes | 3.13 / 3.17 | 0.816 / 0.827 | 0.825 / 0.837 |
| DPS 4x4x4:48 rational | 3 | no | 7.76 / 7.95 | 3.31 / 3.35 | 3.29 / 3.4 |
| DPS 4x4x4:48 rational | 3 | yes | 6.85 / 6.95 | 2.55 / 2.61 | 2.56 / 2.58 |
| DPS 4x4x4:48 accurate | 1 | no | 1.35 / 1.36 | 0.248 / 0.249 | 0.253 / 0.254 |
| DPS 4x4x4:48 accurate | 1 | yes | 1.23 / 1.24 | 0.23 / 0.232 | 0.235 / 0.237 |
| DPS 4x4x4:48 accurate | 2 | no | 1.65 / 1.69 | 0.503 / 0.508 | 0.509 / 0.515 |
| DPS 4x4x4:48 accurate | 2 | yes | 1.28 / 1.32 | 0.416 / 0.42 | 0.423 / 0.426 |
| DPS 4x4x4:48 accurate | 3 | no | 2.57 / 2.61 | 1.24 / 1.25 | 1.24 / 1.27 |
| DPS 4x4x4:48 accurate | 3 | yes | 1.85 / 1.9 | 0.946 / 0.956 | 0.942 / 0.953 |
| DPS 4x4x4:48 accurate_261 | 1 | no | 1.25 / 1.26 | 0.247 / 0.249 | 0.25 / 0.252 |
| DPS 4x4x4:48 accurate_261 | 1 | yes | 1.15 / 1.16 | 0.23 / 0.232 | 0.233 / 0.234 |
| DPS 4x4x4:48 accurate_261 | 2 | no | 1.44 / 1.45 | 0.494 / 0.499 | 0.497 / 0.502 |
| DPS 4x4x4:48 accurate_261 | 2 | yes | 1.12 / 1.14 | 0.409 / 0.414 | 0.414 / 0.421 |
| DPS 4x4x4:48 accurate_261 | 3 | no | 2.24 / 2.31 | 1.2 / 1.22 | 1.21 / 1.22 |
| DPS 4x4x4:48 accurate_261 | 3 | yes | 1.58 / 1.61 | 0.915 / 0.919 | 0.917 / 0.932 |

### A. max-norm, Float64, N = 256, fastmul! (median / max over 10 seeds, eps)

| Scheme | ℓ | sharing | uniform [0,1] | uniform [−1,1] | normal |
| :--- | ---: | :---: | ---: | ---: | ---: |
| BLAS mul! | 0 |  | 544 / 576 | 128 / 176 | 18.3 / 23.9 |
| classical | 1 | no | 192 / 192 | 40 / 48 | 6.9 / 8.06 |
| classical | 1 | yes | 192 / 192 | 40 / 48 | 6.9 / 8.06 |
| classical | 2 | no | 128 / 128 | 32 / 48 | 5.15 / 6.83 |
| classical | 2 | yes | 128 / 128 | 32 / 48 | 5.15 / 6.83 |
| classical | 3 | no | 288 / 320 | 56 / 80 | 9.56 / 12 |
| classical | 3 | yes | 288 / 320 | 56 / 80 | 9.56 / 12 |
| Strassen | 1 | no | 1.3e+03 / 1.5e+03 | 195 / 225 | 34.5 / 45.8 |
| Strassen | 1 | yes | 1.3e+03 / 1.5e+03 | 195 / 225 | 34.5 / 45.8 |
| Strassen | 2 | no | 3.44e+03 / 3.78e+03 | 532 / 554 | 83.8 / 104 |
| Strassen | 2 | yes | 3.44e+03 / 3.78e+03 | 532 / 554 | 83.8 / 104 |
| Strassen | 3 | no | 1.35e+04 / 1.47e+04 | 2.01e+03 / 2.57e+03 | 344 / 400 |
| Strassen | 3 | yes | 1.35e+04 / 1.47e+04 | 2.01e+03 / 2.57e+03 | 344 / 400 |
| Strassen–Winograd | 1 | no | 256 / 320 | 371 / 460 | 61.3 / 88.6 |
| Strassen–Winograd | 1 | yes | 256 / 288 | 366 / 428 | 62.3 / 97.6 |
| Strassen–Winograd | 2 | no | 464 / 512 | 1.5e+03 / 2.12e+03 | 235 / 306 |
| Strassen–Winograd | 2 | yes | 512 / 640 | 1.57e+03 / 1.7e+03 | 244 / 296 |
| Strassen–Winograd | 3 | no | 2.18e+03 / 2.69e+03 | 8.02e+03 / 1.17e+04 | 1.29e+03 / 1.54e+03 |
| Strassen–Winograd | 3 | yes | 2.05e+03 / 2.34e+03 | 8.39e+03 / 1.15e+04 | 1.24e+03 / 1.63e+03 |
| DPS 4x4x4:48 rational | 1 | no | 1.02e+03 / 1.47e+03 | 163 / 176 | 25.7 / 33.9 |
| DPS 4x4x4:48 rational | 1 | yes | 1.01e+03 / 1.22e+03 | 146 / 168 | 23.3 / 31.5 |
| DPS 4x4x4:48 rational | 2 | no | 2.26e+03 / 2.82e+03 | 380 / 420 | 61.1 / 67.7 |
| DPS 4x4x4:48 rational | 2 | yes | 2.13e+03 / 2.5e+03 | 323 / 384 | 50.5 / 62.1 |
| DPS 4x4x4:48 rational | 3 | no | 6.37e+03 / 7.1e+03 | 1.27e+03 / 1.39e+03 | 198 / 261 |
| DPS 4x4x4:48 rational | 3 | yes | 5.62e+03 / 7.71e+03 | 994 / 1.13e+03 | 152 / 188 |
| DPS 4x4x4:48 accurate | 1 | no | 1.18e+03 / 1.54e+03 | 130 / 162 | 20.9 / 25.9 |
| DPS 4x4x4:48 accurate | 1 | yes | 1.09e+03 / 1.22e+03 | 120 / 156 | 20.2 / 24.6 |
| DPS 4x4x4:48 accurate | 2 | no | 3.1e+03 / 4.03e+03 | 218 / 268 | 36.2 / 45.5 |
| DPS 4x4x4:48 accurate | 2 | yes | 2.21e+03 / 2.94e+03 | 187 / 196 | 31.3 / 35.2 |
| DPS 4x4x4:48 accurate | 3 | no | 7.76e+03 / 1.12e+04 | 575 / 674 | 87.6 / 106 |
| DPS 4x4x4:48 accurate | 3 | yes | 4.83e+03 / 7.39e+03 | 438 / 485 | 71.8 / 77.1 |
| DPS 4x4x4:48 accurate_261 | 1 | no | 640 / 704 | 112 / 124 | 17.7 / 23.2 |
| DPS 4x4x4:48 accurate_261 | 1 | yes | 576 / 640 | 102 / 112 | 17 / 20.4 |
| DPS 4x4x4:48 accurate_261 | 2 | no | 960 / 1.09e+03 | 204 / 212 | 30.1 / 35.4 |
| DPS 4x4x4:48 accurate_261 | 2 | yes | 688 / 768 | 158 / 170 | 25 / 30.4 |
| DPS 4x4x4:48 accurate_261 | 3 | no | 1.63e+03 / 2.11e+03 | 470 / 503 | 74 / 86.1 |
| DPS 4x4x4:48 accurate_261 | 3 | yes | 1.02e+03 / 1.34e+03 | 350 / 427 | 53.7 / 68.7 |

### B. normwise error against N, Float32, cut-off 64 (median over 3 seeds, eps(Float32); levels in brackets)

| scheme | N = 256 | N = 512 | N = 1024 | N = 2048 | N = 4096 | N = 8192 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 48 accurate_261 | normal | 0.235 (1) | 0.223 (1) | 0.333 (2) | 0.318 (2) | 0.485 (3) | 0.552 (3) |
| 48 accurate_261 | uniform [0,1] | 1.14 (1) | 1.52 (1) | 1.7 (2) | 2.28 (2) | 2.61 (3) | 4.53 (3) |
| 48 rational | normal | 0.33 (1) | 0.313 (1) | 0.651 (2) | 0.62 (2) | 1.32 (3) | 1.5 (3) |
| 48 rational | uniform [0,1] | 1.94 (1) | 2.59 (1) | 4.86 (2) | 6.52 (2) | 12.5 (3) | 21.8 (3) |
| BLAS mul! | normal | 0.151 | 0.15 | 0.107 | 0.0782 | 0.0595 | 0.052 |
| BLAS mul! | uniform [0,1] | 1.39 | 1.93 | 1.38 | 1.22 | 0.968 | 1.01 |
| Strassen | normal | 0.316 (2) | 0.45 (3) | 0.639 (4) | 0.903 (5) | 1.31 (6) | 2.22 (7) |
| Strassen | uniform [0,1] | 2.18 (2) | 3.79 (3) | 6.5 (4) | 11.2 (5) | 19.7 (6) | 44.3 (7) |
| Strassen–Winograd | normal | 0.562 (2) | 1.03 (3) | 1.96 (4) | 3.63 (5) | 7.02 (6) | 15.6 (7) |
| Strassen–Winograd | uniform [0,1] | 0.583 (2) | 0.639 (3) | 0.809 (4) | 1.17 (5) | 1.96 (6) | 4.49 (7) |
| classical 2x2x2 | normal | 0.0788 (2) | 0.0573 (3) | 0.0429 (4) | 0.0333 (5) | 0.0278 (6) | 0.0287 (7) |
| classical 2x2x2 | uniform [0,1] | 0.438 (2) | 0.386 (3) | 0.409 (4) | 0.509 (5) | 0.697 (6) | 1.26 (7) |

Fitted growth (normal entries): error ∝ N^α over N = 512 … 8192, against log_k γ∞,2:

| scheme | α measured | per-level factor measured | γ∞,2 | log_k γ∞,2 |
| :--- | ---: | ---: | ---: | ---: |
| Strassen–Winograd | 0.97 | 1.97 | 8 | 3 |
| Strassen | 0.56 | 1.49 | 6.83 | 2.77 |
| 48 accurate_261 | 0.32 | 1.58 | 22.6 | 2.25 |
| 48 rational | 0.55 | 2.19 | 38.2 | 2.63 |
| classical 2x2x2 | -0.26 | 0.84 | 2 | 1 |

### C. normwise error against the cut-off, Float32, N = 4096, normal entries (median over 3 seeds, eps(Float32); levels in brackets)

| scheme | cut-off 16 | cut-off 32 | cut-off 64 | cut-off 128 | cut-off 256 | cut-off 512 | cut-off 1024 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Strassen–Winograd | 27.9 (8) | 13.8 (7) | 6.99 (6) | 3.63 (5) | 1.92 (4) | 1.02 (3) | 0.386 (2) |
| Strassen | 3.03 (8) | 1.95 (7) | 1.31 (6) | 0.901 (5) | 0.629 (4) | 0.441 (3) | 0.221 (2) |
| 48 accurate_261 | 0.858 (4) | 0.486 (3) | 0.486 (3) | 0.318 (2) | 0.318 (2) | 0.157 (1) | 0.157 (1) |
| 48 rational | 3.29 (4) | 1.32 (3) | 1.32 (3) | 0.618 (2) | 0.618 (2) | 0.219 (1) | 0.219 (1) |
| classical 2x2x2 | 0.0402 (8) | 0.031 (7) | 0.0278 (6) | 0.031 (5) | 0.0401 (4) | 0.0553 (3) | 0.0553 (2) |

### D. normwise error against N, Float64, cut-off 64, BigFloat (128-bit) reference (median over 2 seeds, eps(Float64); levels in brackets)

| scheme | N = 256 | N = 512 | N = 1024 |
| :--- | ---: | ---: | ---: |
| 48 accurate_261 | normal | 0.233 (1) | 0.224 (1) | 0.333 (2) |
| 48 accurate_261 | uniform [0,1] | 1.14 (1) | 1.53 (1) | 1.72 (2) |
| 48 rational | normal | 0.331 (1) | 0.313 (1) | 0.65 (2) |
| 48 rational | uniform [0,1] | 1.94 (1) | 2.6 (1) | 4.86 (2) |
| BLAS mul! | normal | 0.152 | 0.107 | 0.0785 |
| BLAS mul! | uniform [0,1] | 1.4 | 1.01 | 0.896 |
| Strassen | normal | 0.321 (2) | 0.448 (3) | 0.637 (4) |
| Strassen | uniform [0,1] | 2.21 (2) | 3.8 (3) | 6.5 (4) |
| Strassen–Winograd | normal | 0.559 (2) | 1.04 (3) | 1.95 (4) |
| Strassen–Winograd | uniform [0,1] | 0.606 (2) | 0.664 (3) | 0.815 (4) |
| classical 2x2x2 | normal | 0.0799 (2) | 0.0582 (3) | 0.0433 (4) |
| classical 2x2x2 | uniform [0,1] | 0.47 (2) | 0.424 (3) | 0.444 (4) |

Julia 1.13.3, apple-m1, 4 threads, BLAS: libopenblas64_.0.3.30.dylib
