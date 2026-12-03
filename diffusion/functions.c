#include"common.h"

#include"functions.h"


double zero(double x, double y, double z)
{
  return(0.);
}


double lin_x(double x, double y, double z)
{
  return(x);
}


double lin_y(double x, double y, double z)
{
  return(y);
}


double lin_z(double x, double y, double z)
{
  return(z);
}


double cst_f(double x, double y, double z)
{
  return(2.0);
}

double falea(double x, double y, double z)
{
  static int n_call=0, max_call=RAND_MAX;

  if(n_call==0) {
    srand(clock());
  }
  n_call = (++n_call < max_call ? n_call : 0);
  return((double)rand() / (double)RAND_MAX - 0.5);
}


static double ref(double t)
{
  return(t * (1. - t));
}


static double d_ref(double t)
{
  return(1. - 2.*t);
}


static double d2_ref(double t)
{
  return(-2.);
}


double sol0(double x, double y, double z)
{
  return(ref(x)*ref(y)*ref(z));
}


double lapla_sol0(double x, double y, double z)
{
  return( -DIFF_NU *
      (d2_ref(x)*ref(y)*ref(z) +
      ref(x)*d2_ref(y)*ref(z) +
      ref(x)*ref(y)*d2_ref(z)) );
}

double lapla_sol0_p_sol0(double x, double y, double z)
{
  return( sol0(x,y,z) -DIFF_NU *
      (d2_ref(x)*ref(y)*ref(z) +
      ref(x)*d2_ref(y)*ref(z) +
      ref(x)*ref(y)*d2_ref(z)) );
}

static double grad_sol0(double x, double y, double z)
{
  return( CONV_A*d_ref(x)*ref(y)*ref(z) +
      CONV_B*ref(x)*d_ref(y)*ref(z) +
      CONV_C*ref(x)*ref(y)*d_ref(z));
}


/* _s comme stationnaire */
double rhs0_s(double x, double y, double z)
{
  return(lapla_sol0(x,y,z) + grad_sol0(x,y,z));
}


double prodCos(double x, double y, double z)
{
  double c1, c2, c3;

  c1 = cos(2.*M_PI*x);
  c2 = cos(4.*M_PI*y);
  c3 = cos(6.*M_PI*z);
  return(c1*c2*c3);
}


double expProdCos(double x, double y, double z)
{
  return(prodCos(x,y,z)*exp(- 0.5 * (DIFF_NU-CONV_R) / DIFF_NU * (x+y+z)));
}


double exp_pos(double x, double y, double z)
{
  return(exp(0.5 * (DIFF_NU-CONV_R) / DIFF_NU * (x+y+z)));
}


double vec_propre(double x, double y, double z)
{
  double s1, s2, s3;

  s1 = sin(x*M_PI);
  s2 = sin(y*M_PI);
  s3 = sin(z*M_PI);

  return(1.0 + s1*s2*s3);
}

double uniforme(double x, double y, double z) {
  return(1.0);
}


