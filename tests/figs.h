/* Shared by the figure generators (tests/theory_figs.c and tests/figs_*.c). */
#ifndef FIGS_H
#define FIGS_H

#include <stdio.h>

/* docs/theory/figures/values.md, open while the figures are written. */
extern FILE *values;

/* The path of a file in the figure directory; valid until the next call. */
const char *fig_path(const char *name);

/* One generator per model; each returns 0 on success. */
int figs_qr(void);
int figs_svd(void);
int figs_condition(void);
int figs_cg(void);
int figs_stationary(void);

#endif
