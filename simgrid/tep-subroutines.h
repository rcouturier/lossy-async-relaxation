#ifndef TEP_SUBROUTINES_H
#define TEP_SUBROUTINES_H

#include"solver-data.h"
#include"analyze.h"

extern void minmax(int n, double *x, double *min, double *max);

extern int diffMatrix(solverData_t *solver, double *codif, double *matrix,
    double hi[3], double alpha, double lambda);

extern int getNImage(analyze_t *ana);

extern int readAnalyze4D_img(analyze_t *ana, char *image);

extern void ecrire_vtk(char *fname, int npx, int npy, int npz,
    double hx, double hy, double hz, double *I_vec);

extern void fill_deltasq(double hi[3], int dim_x[4], double *x,
    int dim_y[3], double *y, int dim_z[4], double *z,
    double *Im_glob);

extern int loadMask(char *mask_file, int n_val, char *mask, int *n_pos);

extern void dpartition(int n, double *X, double piv, int *n_le);

extern int dqsort(int n, double *X, int debug);

extern int check_sort(int n, double *X);

extern double sigmaDelta(int mem_offset[4],
    int dim_x[4], int dim_y[4], int dim_z[4],
    double *mem_delta, int n_mask, char *mask);

extern void matrix_offdiag_x(double h, int dim_codif_x[4], double *codif_x,
    double *low_x, double *up_x);

extern void matrix_offdiag_y(double h, int dim_codif_y[4], double *codif_y,
    double *low_y, double *up_y);

extern void matrix_offdiag_z(double h, int dim_codif_z[4], double *codif_z,
    double *low_z, double *up_z);

extern void matrix_diag_loc(int nnn_par, double lambda, double alpha,
    double *mat);

extern int check_matrix(int nnn_par, double *mat);

#endif
