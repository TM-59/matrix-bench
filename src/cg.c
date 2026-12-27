/* Conjugate gradients (Hestenes and Stiefel) and steepest descent. */
#include "cg.h"

#include <math.h>

static double dot(int n, const double *x, const double *y)
{
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum += x[i] * y[i];
    }
    return sum;
}

static void times(int n, const double *a, const double *x, double *y)
{
    for (int i = 0; i < n; i++) {
        y[i] = dot(n, a + i * n, x);
    }
}

int cg_start(CG *s, int n, const double *b)
{
    if (n < 1 || n > CG_MAX) {
        return -1;
    }
    s->n = n;
    for (int i = 0; i < n; i++) {
        s->x[i] = 0;
        s->r[i] = s->p[i] = b[i];
    }
    s->rr = dot(n, b, b);
    return 0;
}

double cg_step(CG *s, const double *a)
{
    double ap[CG_MAX];
    int n = s->n;
    if (s->rr == 0) {
        return 0;
    }
    times(n, a, s->p, ap);
    double pap = dot(n, s->p, ap);
    if (!(pap > 0)) {
        return NAN;
    }
    double alpha = s->rr / pap;
    for (int i = 0; i < n; i++) {
        s->x[i] += alpha * s->p[i];
        s->r[i] -= alpha * ap[i];
    }
    double rr = dot(n, s->r, s->r), beta = rr / s->rr;
    for (int i = 0; i < n; i++) {
        s->p[i] = s->r[i] + beta * s->p[i];
    }
    s->rr = rr;
    return alpha;
}

double steepest_step(int n, const double *a, const double *b, double *x)
{
    double r[CG_MAX], ar[CG_MAX];
    if (n < 1 || n > CG_MAX) {
        return NAN;
    }
    times(n, a, x, r);
    for (int i = 0; i < n; i++) {
        r[i] = b[i] - r[i];
    }
    double rr = dot(n, r, r);
    if (rr == 0) {
        return 0;
    }
    times(n, a, r, ar);
    double rar = dot(n, r, ar);
    if (!(rar > 0)) {
        return NAN;
    }
    for (int i = 0; i < n; i++) {
        x[i] += rr / rar * r[i];
    }
    return rr / rar;
}

double a_norm(int n, const double *a, const double *e)
{
    double sum = 0;
    for (int i = 0; i < n; i++) {
        sum += e[i] * dot(n, a + i * n, e);
    }
    return sqrt(sum);
}

double cg_bound(double kappa, int k)
{
    double root = sqrt(kappa);
    return 2 * pow((root - 1) / (root + 1), k);
}

double steepest_bound(double kappa, int k)
{
    return pow((kappa - 1) / (kappa + 1), k);
}
