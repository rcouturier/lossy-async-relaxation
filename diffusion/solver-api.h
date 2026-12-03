#ifndef SOLVER_API_H
#define SOLVER_API_H

#include<mpi.h>

#include"solver-data.h"

extern int solverInit(solverData_t *alldat, MPI_Comm mpiEnv,
    int nx, int ny, int nz, int async, int sz,char *msg);

extern int solverReset(solverData_t *alldat);

extern void setNRelax(solverData_t *alldat, int n_relax);
extern void makeReport(solverData_t *alldat, char *keyword);
extern int solverDump(solverData_t *alldat, double *x_n, const char *prefix);
extern int solverLoad(solverData_t *alldat, double *x_n, const char *prefix);
extern double sz_t_comp, sz_t_decomp, sz_bytes_raw, sz_bytes_comp, t_compute;
extern long sz_nmsg;
extern int sz_check;
extern int sz_ssend;
extern int sync_nb;
extern double sz_err_max;

extern int solverSolve(solverData_t *alldat,
    double *matrix, double *x_n, double *rhs,
    int n_max, double tol, double *tmp1, double *tmp2,
    double *tmp3, double *tmp4);

extern void my_dinit(int n, double val, double *tab, int stride);
extern void my_daxpy(int n, double a, double *x, int sx, double *y, int sy);
extern void my_dcpy(int n, double *x, double *y);
extern double my_dnrm2(int n, double *X, int incr);
extern double my_dnrminf(int n, double *X, int incr);
extern void my_dscal(int n, double a, double *x, int sx);

extern void applyFuncParallel(solverData_t *alldat,
    double (*dfunc)(double,double,double), double *Vec);

extern int solverScatter(solverData_t *alldat, double *source, double *buffer,
    double *localout);

extern int solverGather(solverData_t *alldat, double *localin, double *bufrecv,
    double *dest);

extern int synchroVec_2(solverData_t *alldat, double *Vec, int force_sync);

extern int matVecParallele(solverData_t *alldat, double *A, double *X,
    double *Y, int force_sync);

#endif
