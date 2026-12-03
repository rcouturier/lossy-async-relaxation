#ifndef FUNCTIONS_H
#define FUNCTIONS_H

#define DIFF_NU (1.0)
#define CONV_R (1.1)
#define CONV_A (0.5)
#define CONV_B (1.5)
#define CONV_C (-0.5)

extern double zero(double x, double y, double z);
extern double lin_x(double x, double y, double z);
extern double lin_y(double x, double y, double z);
extern double lin_z(double x, double y, double z);
extern double sol0(double x, double y, double z);
extern double rhs0_s(double x, double y, double z);
extern double cst_f(double x, double y, double z);
extern double falea(double x, double y, double z);
extern double prodCos(double x, double y, double z);
extern double expProdCos(double x, double y, double z);
extern double exp_pos(double x, double y, double z);

extern double lapla_sol0(double x, double y, double z);
extern double lapla_sol0_p_sol0(double x, double y, double z);

extern double vec_propre(double x, double y, double z);
extern double uniforme(double x, double y, double z);

#endif
