/* Jacobi and Gauss-Seidel iteration against theory: docs/theory/06-stationary-iterations.md
 * (S16-S18). The solution x is chosen first and b = a x. */
#include "../src/stationary.h"
#include "check.h"
#include "matrices.h"

#include <math.h>

static const double PI = 3.14159265358979323846;

typedef int Step(int n, const double *a, const double *b, double *x);

static double radius(int n, const double *a, Step *step)
{
    static double g[STATIONARY_MAX * STATIONARY_MAX];
    return iteration_matrix(n, a, step, g) == 0 ? spectral_radius(n, g) : NAN;
}

/* The geometric mean of the factor per step of the error between the steps from and to. */
static double observed_rate(int n, const double *a, Step *step, int from, int to, uint64_t *seed)
{
    double x[STATIONARY_MAX], b[STATIONARY_MAX], y[STATIONARY_MAX] = {0}, first = NAN, last = NAN;
    for (int i = 0; i < n; i++) {
        x[i] = random_unit(seed);
    }
    multiply(n, n, 1, a, x, b);
    for (int k = 1; k <= to; k++) {
        if (step(n, a, b, y) != 0) {
            return NAN;
        }
        double e[STATIONARY_MAX];
        for (int i = 0; i < n; i++) {
            e[i] = y[i] - x[i];
        }
        last = root_sum_square(n, e);
        first = k == from ? last : first;
    }
    return pow(last / first, 1.0 / (to - from));
}

/* S16: the error falls by the spectral radius per step; for the second difference matrix that is
 * cos(pi / (n + 1)) and its square. */
static void test_observed_rate_is_the_spectral_radius(void)
{
    uint64_t seed = 51;
    double a[STATIONARY_MAX * STATIONARY_MAX];
    for (int n = 5; n <= 20; n += 5) {
        second_difference(n, a);
        double c = cos(PI / (n + 1));
        CHECK_REL(radius(n, a, jacobi_step), c, 1e-10);
        CHECK_REL(radius(n, a, gauss_seidel_step), c * c, 1e-10);
        int from = 2 * n * n / 5 * 2, to = from * 3 / 2; /* 20 to 30 steps for n = 5, 320 to 480 for 20 */
        CHECK_REL(observed_rate(n, a, jacobi_step, from, to, &seed), c, 1e-6);
        CHECK_REL(observed_rate(n, a, gauss_seidel_step, from / 2, to / 2, &seed), c * c, 1e-6);
    }
}

/* S16: a radius above 1 diverges at that rate. */
static void test_divergence_at_the_spectral_radius(void)
{
    const double a[9] = {1, 0.8, 0.8, 0.8, 1, 0.8, 0.8, 0.8, 1};
    uint64_t seed = 52;
    CHECK_REL(radius(3, a, jacobi_step), 1.6, 1e-10);
    CHECK_REL(observed_rate(3, a, jacobi_step, 30, 60, &seed), 1.6, 1e-6);
}

/* S17: for tridiagonal matrices the radius of Gauss-Seidel is the square of that of Jacobi. */
static void test_gauss_seidel_is_twice_as_fast_on_tridiagonal_matrices(void)
{
    enum { N = 12 };
    uint64_t seed = 53;
    for (int m = 0; m < 5; m++) {
        double a[N * N] = {0};
        for (int i = 0; i < N; i++) { /* symmetric, so that the eigenvalues are real */
            a[i * N + i] = 2 + random_unit(&seed);
            if (i > 0) {
                a[i * N + i - 1] = a[(i - 1) * N + i] = random_unit(&seed);
            }
        }
        double j = radius(N, a, jacobi_step);
        CHECK_REL(radius(N, a, gauss_seidel_step), j * j, 1e-8);
    }
}

/* S17: in general either method can converge where the other does not. */
static void test_neither_method_implies_the_other(void)
{
    const double a[9] = {1, 2, -2, 1, 1, 1, 2, 2, 1}, c[9] = {2, -1, 1, 2, 2, 2, -1, -1, 2};
    double b[3] = {1, 3, 5}, x[3] = {7, 7, 7}; /* the solution is (1, 1, 1) */
    CHECK_LE(radius(3, a, jacobi_step), 1e-4); /* 0, but a triple one: the root of the rounding error */
    CHECK_REL(radius(3, a, gauss_seidel_step), 2, 1e-10);
    for (int k = 0; k < 3; k++) {
        CHECK(jacobi_step(3, a, b, x) == 0);
    }
    CHECK(x[0] == 1 && x[1] == 1 && x[2] == 1); /* the matrix is nilpotent: exact after 3 steps */
    CHECK_REL(radius(3, c, jacobi_step), sqrt(5) / 2, 1e-10);
    CHECK_REL(radius(3, c, gauss_seidel_step), 0.5, 1e-7); /* a double eigenvalue */
}

/* S18: with the row sums q < 1 the largest error falls by q or more in every step of both. */
static void test_diagonal_dominance_contracts(void)
{
    enum { N = 15 };
    const double size[3] = {0.5, 0.9, 0.99};
    uint64_t seed = 54;
    for (int m = 0; m < 30; m++) {
        double a[N * N], x[N], b[N], q = size[m % 3];
        for (int i = 0; i < N; i++) {
            double sum = 0;
            for (int j = 0; j < N; j++) {
                a[i * N + j] = random_unit(&seed);
                sum += j == i ? 0 : fabs(a[i * N + j]);
            }
            a[i * N + i] = (i % 2 ? -1 : 1) * sum / q;
            x[i] = random_unit(&seed);
        }
        CHECK(fabs(dominance(N, a) - q) < 1e-14);
        multiply(N, N, 1, a, x, b);
        CHECK(radius(N, a, jacobi_step) <= q && radius(N, a, gauss_seidel_step) <= q);
        for (int method = 0; method < 2; method++) {
            double y[N] = {0}, before = 0;
            for (int i = 0; i < N; i++) {
                before = worse(before, fabs(x[i]));
            }
            for (int k = 0; k < 20 && before > 1e-12; k++) {
                CHECK((method ? gauss_seidel_step : jacobi_step)(N, a, b, y) == 0);
                double e = 0;
                for (int i = 0; i < N; i++) {
                    e = worse(e, fabs(y[i] - x[i]));
                }
                CHECK(e <= q * before + 1e-14);
                before = e;
            }
        }
    }
}

/* S18: Gauss-Seidel converges for every symmetric positive definite matrix and lowers the A-norm of
 * the error in every step; Jacobi need not converge. */
static void test_positive_definite_matrices(void)
{
    enum { N = 12 };
    double l[N], q[N * N], a[N * N];
    uint64_t seed = 55;
    int jacobi_diverges = 0;
    for (int m = 0; m < 30; m++) {
        for (int i = 0; i < N; i++) {
            l[i] = pow(100, (double)i / (N - 1));
        }
        random_orthogonal(N, &seed, q);
        symmetric_spectrum(N, l, q, a);
        CHECK(radius(N, a, gauss_seidel_step) < 1);
        jacobi_diverges += radius(N, a, jacobi_step) > 1;
        double e[N], ae[N], zero[N] = {0}, before = INFINITY;
        for (int i = 0; i < N; i++) {
            e[i] = random_unit(&seed);
        }
        for (int k = 0; k < 50; k++) {
            double energy;
            multiply(N, N, 1, a, e, ae);
            multiply(1, N, 1, e, ae, &energy);
            CHECK(energy < before);
            before = energy;
            CHECK(gauss_seidel_step(N, a, zero, e) == 0);
        }
    }
    printf("  Jacobi diverges for %d of 30\n", jacobi_diverges);
    CHECK(jacobi_diverges > 0);
}

static void test_wrong_input(void)
{
    double a[4] = {0, 1, 1, 1}, b[2] = {1, 1}, x[2] = {0, 0}, g[4];
    CHECK(jacobi_step(2, a, b, x) == -1 && gauss_seidel_step(2, a, b, x) == -1);
    CHECK(iteration_matrix(2, a, jacobi_step, g) == -1);
    CHECK(jacobi_step(STATIONARY_MAX + 1, a, b, x) == -1);
    CHECK(isnan(spectral_radius(0, g)) && isnan(dominance(0, a)));
}

int main(void)
{
    RUN(test_observed_rate_is_the_spectral_radius);
    RUN(test_divergence_at_the_spectral_radius);
    RUN(test_gauss_seidel_is_twice_as_fast_on_tridiagonal_matrices);
    RUN(test_neither_method_implies_the_other);
    RUN(test_diagonal_dominance_contracts);
    RUN(test_positive_definite_matrices);
    RUN(test_wrong_input);
    CHECK_DONE();
}
