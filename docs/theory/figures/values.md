# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

Symmetric matrix H diag(10, lambda2, 3, 1, -0.5) H with u = (1, 2, 3, 4, 5); non-symmetric S diag(5, -4, 2, 1) S^-1; start (1, ..., 1) / sqrt(n).

| Figure | Point | Value |
|---|---|---|
| convergence | r = 0.5 | tan angle at step 10 1.955e-04, 40 1.819e-13, rate 0.499984414 |
| convergence | r = 0.7 | tan angle at step 10 5.650e-03, 40 1.273e-07, rate 0.699999975 |
| convergence | r = 0.9 | tan angle at step 10 6.974e-02, 40 2.956e-03, rate 0.900000000 |
| rate | symmetric, r = 0.50 | direction 0.499984 (r), Rayleigh 0.241475 (r^2 = 0.2500) |
| rate | symmetric, r = 0.60 | direction 0.600000 (r), Rayleigh 0.357125 (r^2 = 0.3600) |
| rate | symmetric, r = 0.70 | direction 0.700000 (r), Rayleigh 0.488900 (r^2 = 0.4900) |
| rate | symmetric, r = 0.80 | direction 0.800000 (r), Rayleigh 0.639671 (r^2 = 0.6400) |
| rate | symmetric, r = 0.90 | direction 0.900000 (r), Rayleigh 0.810517 (r^2 = 0.8100) |
| rate | non-symmetric, r = 0.80 | direction 0.801671, Rayleigh 0.790956 |
| rayleigh | step 5 | symmetric 3.467e-03, non-symmetric 1.716e+00 |
| rayleigh | step 10 | symmetric 9.575e-05, non-symmetric 8.219e-01 |
| rayleigh | step 15 | symmetric 2.705e-06, non-symmetric 1.566e-01 |
| rayleigh | step 20 | symmetric 7.640e-08, non-symmetric 6.612e-02 |
| rayleigh | step 25 | symmetric 2.158e-09, non-symmetric 2.017e-02 |
| rayleigh | step 30 | symmetric 6.096e-11, non-symmetric 6.774e-03 |
| rayleigh | step 35 | symmetric 1.721e-12, non-symmetric 2.202e-03 |
| rayleigh | step 40 | symmetric 4.796e-14, non-symmetric 7.234e-04 |
| residual | steps 0 to 60 | distance to the nearest eigenvalue below the residual at every step: yes; |rho - lambda1| below the residual from step 1 on |
