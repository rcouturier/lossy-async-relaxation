#ifndef PAGERANK_API_H
#define PAGERANK_API_H

#include "pagerank-data.h"

int pagerankInit(pagerankData_t *pr, MPI_Comm comm,
                 int n_global, int halo_size,
                 int *in_ptr, int *in_src, double *in_coeff, int nnz,
                 int async, int sz, double damping, double tol);

int pagerankSolve(pagerankData_t *pr, int n_max);

int pagerankReset(pagerankData_t *pr);

void pagerankStats(pagerankData_t *pr);
void pagerankDump(pagerankData_t *pr, const char *fname);
int pagerankLoad(pagerankData_t *pr, const char *fname);
extern int pr_sz_check;
extern int pr_use_ssend;

#endif /* PAGERANK_API_H */
