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
| qr plain | column 1 | rate over steps 20 to 30: 0.499999989, ratio 0.5000 |
| qr plain | column 2 | rate over steps 20 to 30: 0.625000028, ratio 0.6250 |
| qr plain | column 3 | rate over steps 20 to 30: 0.499999989, ratio 0.5000 |
| qr plain | column 4 | rate over steps 20 to 30: 0.400000000, ratio 0.4000 |
| qr spectra | circulant, n = 32 | 42 double steps, largest error 8.1e-15 |
| qr shift | Wilkinson, step 0 | 2.791e-01 |
| qr shift | Wilkinson, step 1 | 1.639e-04 |
| qr shift | Wilkinson, step 2 | 1.832e-15 |
| qr shift | Wilkinson, step 3 | 1.958e-45 |
| qr shift | no shift, step 0 | 2.791e-01 |
| qr shift | no shift, step 1 | 4.010e-01 |
| qr shift | no shift, step 2 | 8.162e-01 |
| qr shift | no shift, step 3 | 2.235e+00 |
| qr shift | no shift, step 4 | 2.490e+00 |
| qr shift | no shift, step 5 | 8.705e-01 |
| qr shift | no shift, step 6 | 5.151e-01 |
| qr shift | no shift, step 7 | 4.684e-01 |
| qr shift | no shift, step 8 | 3.070e-01 |
| qr shift | no shift, step 9 | 1.666e-01 |
| qr shift | no shift, step 10 | 8.512e-02 |
| qr shift | no shift, step 11 | 4.280e-02 |
| qr shift | no shift, step 12 | 2.143e-02 |
| qr shift | no shift, step 13 | 1.072e-02 |
| qr shift | no shift, step 14 | 5.359e-03 |
| qr shift | no shift, step 15 | 2.680e-03 |
| qr shift | no shift, step 16 | 1.340e-03 |
| qr shift | no shift, step 17 | 6.699e-04 |
| qr shift | no shift, step 18 | 3.350e-04 |
| qr shift | no shift, step 19 | 1.675e-04 |
| qr shift | no shift, step 20 | 8.374e-05 |
| qr shift | no shift, step 21 | 4.187e-05 |
| qr shift | no shift, step 22 | 2.093e-05 |
| qr shift | no shift, step 23 | 1.047e-05 |
| qr shift | no shift, step 24 | 5.234e-06 |
| qr shift | no shift, step 25 | 2.617e-06 |
| qr shift | no shift, step 26 | 1.308e-06 |
| qr shift | no shift, step 27 | 6.542e-07 |
| qr shift | no shift, step 28 | 3.271e-07 |
| qr shift | no shift, step 29 | 1.636e-07 |
| qr shift | no shift, step 30 | 8.178e-08 |
| svd values | kernel 1 / (1 + (x - y)^2) | 17 sweeps, sigma_1 = 26.6472, 11 of 30 above 1e-10 sigma_1 |
| svd values | difference matrix | 9 sweeps, sigma_1 = 1.9974, 30 of 30 above 1e-10 sigma_1 |
| svd values | random matrix | 9 sweeps, sigma_1 = 6.6603, 30 of 30 above 1e-10 sigma_1 |
| svd error | k = 0 | 2-norm 4.126868, sigma_(k+1) 4.126868, Frobenius 9.205872 |
| svd error | k = 3 | 2-norm 3.167240, sigma_(k+1) 3.167240, Frobenius 6.575612 |
| svd error | k = 6 | 2-norm 2.368507, sigma_(k+1) 2.368507, Frobenius 4.214128 |
| svd error | k = 9 | 2-norm 1.631486, sigma_(k+1) 1.631486, Frobenius 2.240807 |
| svd error | k = 12 | 2-norm 0.000000, sigma_(k+1) 0.000000, Frobenius 0.000000 |
| svd error | all k | largest distance from the theory 1.2e-14 |
| svd rivals | rank 3, h = 1e-03 | excess 2.40e-07 (2-norm), 2.63e-06 (Frobenius) |
| svd rivals | rank 3, h = 1e-02 | excess 1.10e-06 (2-norm), 1.93e-04 (Frobenius) |
| svd rivals | rank 3, h = 1e-01 | excess 9.27e-04 (2-norm), 1.87e-02 (Frobenius) |
| svd rivals | rank 3, h = 1e+00 | excess 2.32e-01 (2-norm), 2.35e-01 (Frobenius) |
| condition amplification | kappa = 1e0 | worst case 1, largest of 2000 random 1, median 1 |
| condition amplification | kappa = 1e1 | worst case 10, largest of 2000 random 5.024, median 0.997 |
| condition amplification | kappa = 1e2 | worst case 100, largest of 2000 random 10.72, median 0.9824 |
| condition amplification | kappa = 1e3 | worst case 1000, largest of 2000 random 12.27, median 0.9582 |
| condition amplification | kappa = 1e4 | worst case 10000, largest of 2000 random 32.47, median 1.009 |
| condition amplification | kappa = 1e5 | worst case 100000, largest of 2000 random 65.98, median 0.9866 |
| condition amplification | kappa = 1e6 | worst case 1000000, largest of 2000 random 36.72, median 1.026 |
| condition matrix | kappa e = 0.20 | bound 0.250000, worst change 0.250000, largest of 200 random 0.1134 |
| condition matrix | kappa e = 0.50 | bound 1.000000, worst change 1.000000, largest of 200 random 0.5411 |
| condition matrix | kappa e = 0.80 | bound 4.000000, worst change 4.000000, largest of 200 random 0.5326 |
| condition hilbert | n = 2 | kappa 1.9281e+01, relative error of the solution 5.7e-16 |
| condition hilbert | n = 3 | kappa 5.2406e+02, relative error of the solution 8.0e-15 |
| condition hilbert | n = 4 | kappa 1.5514e+04, relative error of the solution 3.9e-13 |
| condition hilbert | n = 5 | kappa 4.7661e+05, relative error of the solution 3.5e-13 |
| condition hilbert | n = 6 | kappa 1.4951e+07, relative error of the solution 3.1e-10 |
| condition hilbert | n = 7 | kappa 4.7537e+08, relative error of the solution 1.4e-08 |
| condition hilbert | n = 8 | kappa 1.5258e+10, relative error of the solution 2.2e-07 |
| condition hilbert | n = 9 | kappa 4.9315e+11, relative error of the solution 1.0e-05 |
| condition hilbert | n = 10 | kappa 1.6026e+13, relative error of the solution 1.6e-04 |
| condition hilbert | n = 11 | kappa 5.2307e+14, relative error of the solution 4.6e-03 |
| condition hilbert | n = 12 | kappa 1.7132e+16, relative error of the solution 1.7e-01 |
| cg distinct | 2 eigenvalues, step 1 | relative error 2.5e-01 |
| cg distinct | 2 eigenvalues, step 2 | relative error 7.3e-16 |
| cg distinct | 4 eigenvalues, step 3 | relative error 5.6e-02 |
| cg distinct | 4 eigenvalues, step 4 | relative error 2.9e-15 |
| cg distinct | 6 eigenvalues, step 5 | relative error 3.0e-02 |
| cg distinct | 6 eigenvalues, step 6 | relative error 2.8e-14 |
| cg orthogonal | kappa = 1e+02, step 20 | largest cosine 7.7e-11, relative error 3.7e-03 |
| cg orthogonal | kappa = 1e+02, step 40 | largest cosine 2.4e-01, relative error 7.3e-06 |
| cg orthogonal | kappa = 1e+02, step 60 | largest cosine 2.9e-01, relative error 5.3e-09 |
| cg orthogonal | kappa = 1e+04, step 20 | largest cosine 3.1e-03, relative error 2.7e-02 |
| cg orthogonal | kappa = 1e+04, step 40 | largest cosine 1.5e-01, relative error 7.1e-03 |
| cg orthogonal | kappa = 1e+04, step 60 | largest cosine 1.1e-01, relative error 2.6e-03 |
| cg bound | kappa = 100, step 0 | conjugate gradients 1.00e+00, bound 2.00e+00; steepest descent 1.00e+00, bound 1.00e+00 |
| cg bound | kappa = 100, step 20 | conjugate gradients 7.32e-04, bound 3.61e-02; steepest descent 7.09e-03, bound 6.70e-01 |
| cg bound | kappa = 100, step 40 | conjugate gradients 5.09e-08, bound 6.53e-04; steepest descent 1.63e-03, bound 4.49e-01 |
| cg bound | kappa = 100, step 60 | conjugate gradients 7.03e-16, bound 1.18e-05; steepest descent 8.22e-04, bound 3.01e-01 |
| stationary rate | Jacobi, n = 20 | rate over steps 200 to 400: 0.988830824, radius 0.988830826 |
| stationary rate | Gauss-Seidel, n = 20 | rate over steps 200 to 400: 0.977786400, radius 0.977786403 |
| stationary square | 60 tridiagonal matrices, n = 6 | largest relative distance from the square 2.4e-15 |
| stationary dominance | 80 matrices, n = 15 | largest radius / q: Jacobi 1.000000, Gauss-Seidel 0.237384 |
