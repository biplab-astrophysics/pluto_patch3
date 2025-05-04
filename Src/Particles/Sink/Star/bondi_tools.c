#include "pluto.h"


#define EPS 1E-8
#define TOL 1e-10
#define MAX_ITER 100

#define Nalpha  10000

typedef struct{
  double x;
  double gamma;
} func_param;

double **BondiAlphaTab;
double  *BondiXTab;
int      Ngamma;
double   start_xbondi, end_xbondi;

/* ********************************************************************* */
double CalculateBondiLambda(double gamma)
/*!
 *********************************************************************** */
{
  if (gamma == 1.0){
    return 0.25*exp(1.5);
  }else if (gamma > 1.66){
    return 0.25;
  }else{
    double lambda;
    
    lambda = pow(0.5, (gamma+1)/(2.*gamma-2.))*
             pow((5. - 3.*gamma)/4., -(5. - 3.*gamma)/(2.*gamma-2.));
    return lambda;
  }
}

/* ********************************************************************* */
int GetGammaIndex(double gamma)
/*!
 *********************************************************************** */
{
  #if EOS != POLYTROPIC
    return 0;
  #else
    int n, i;
    for (i=0; i<= g_npolytrope; i++){
      if (gamma = g_polytropeGamma[i]) return i;
    }
  #endif
}

/* ********************************************************************* */
void CreateBondiProfileTable()
/*!
 *********************************************************************** */
{
  #if EOS != POLYTROPIC
    Ngamma = 1;
  #else
    Ngamma = g_npolytrope;
  #endif

  if (BondiAlphaTab == NULL) BondiAlphaTab = ARRAY_2D(Ngamma, Nalpha, double);
  if (BondiXTab == NULL)     BondiXTab     = ARRAY_1D(Nalpha, double);
  
  double start = 0.001;
  double end   = 20.0;
  int i, n;
  
  start_xbondi = start;
  end_xbondi   = end;
  
  double *x = MakePoints(start, end, Nalpha);
  memcpy(BondiXTab, x, Nalpha*sizeof(double));
  
  double *guess = ARRAY_1D(Nalpha, double);
  double  gamma, x_sonic, y0, lambda;
  func_param p;
  double y, alpha;
  int    status;
  
  #if EOS != POLYTROPIC
    #if EOS == ISOTHERMAL
    gamma = 1.;
    #elif EOS == IDEAL
    gamma = g_gamma;
    #endif

    x_sonic = CalculateSonicPoint(gamma);
    p.gamma = gamma;
  
    guess[0] = 3.;
    for (i=0; i<Nalpha; i++){
      p.x = x[i];
      y0 = (x[i]> x_sonic) ? guess[i]/2.0 : guess[i];
    
      status = FindRootNewton(BondiEquation, NULL, &p, y0, &y);
      if (status == 2){
        print("Error: FindRootNewton(), code 2.\n");
        QUIT_PLUTO(1);
      }
      lambda = CalculateBondiLambda(gamma);
      
      if (gamma ==  1.0 || gamma > 1.66){
        alpha = lambda/(POW2(x[i])*y);
      }else{
        alpha = pow(lambda/(POW2(x[i])*y),2./(gamma+1.));
      }
      
      BondiAlphaTab[0][i] = alpha;
      guess[i+1] = y;
    }
  
  #elif EOS == POLYTROPIC
    for (n=0; n<g_npolytrope; n++){
      gamma = g_polytropeGamma[n];
    
      x_sonic = CalculateSonicPoint(gamma);
      p.gamma = gamma;
    
      guess[0] = 3.;
      for (i=0; i<Nalpha; i++){
        p.x = x[i];
        y0 = (x[i]> x_sonic) ? guess[i]/2.0 : guess[i];
      
        status = FindRootNewton(BondiEquation, NULL, &p, y0, &y);
        if (status == 2){
          print("Error: FindRootNewton(), code 2.\n");
          QUIT_PLUTO(1);
        }
        lambda = CalculateBondiLambda(gamma);
      
        if (gamma ==  1.0 || gamma > 1.66){
          alpha = lambda/(POW2(x[i])*y);
        }else{
          alpha = pow(lambda/(POW2(x[i])*y),2./(gamma+1.));
        }
      
        BondiAlphaTab[n][i] = alpha;
        guess[i+1] = y;
      }
    }
  #endif
  
  FreeArray1D((void *) x);
  FreeArray1D((void *) guess);
}

/* ********************************************************************* */
double NumericalDerivative(Function f, void *p, double x)
/*! Compute the numerical derivative for a given function.
 *********************************************************************** */
{
  return (f(x + EPS, p) - f(x - EPS, p))/(2.0*EPS);
}

/* ********************************************************************* */
int FindRootNewton(Function f, Function df, void *param, double x0, double *root)
/*!
 * On success, the function returns 0. It returns 1 if the given tolerance
 * can not be achieved within MAX_ITER step. Returns 2, if the derivative 
 * is too small.
 *********************************************************************** */
{
  int iter;
  double fx, dfx;
  double dx, x_new;
  double x = x0;
  
  for (iter=0; iter<=MAX_ITER; iter++){
    fx = f(x, param);
    dfx;
  
    if (df != NULL){
      dfx = df(x, param);
    }else{
      dfx = NumericalDerivative(f, param, x);
    }
    
    if (fabs(dfx) < 1.e-12){
      // Return 2 if the derivative value is too small.
      return 2;
    }
    
    dx = -fx/dfx;
    x_new = x + dx;
    
    // damping for large steps
    if (fabs(dx) > 1.){
      dx *= 0.5;
      x_new = x + dx; 
    }
    
    /* For particularly bondi equation. If x_new becomes 
       negative, the function value becomes Nan.
       Avoid that by setting a smll positive value */
    if (x_new<0.) x_new = 1e-7;

    if (fabs(dx) < TOL) {
      /* Return 0 if the root is found successfully */
      *root = x_new;
      return 0;
    }

    x = x_new;
  }  

  /* Return 1 if the desired tolerance can not be reached. */
  *root = x;
  return 1;
}

/* ********************************************************************* */
double BondiEquation(double y, void *param)
/*!
 *********************************************************************** */
{
  double f, lambda;
  func_param *p = (func_param *) param;
  
  double     x = p->x;
  double gamma = p->gamma;
  
  if (gamma == 1.0){
    lambda = CalculateBondiLambda(gamma);
    f = 0.5*(y*y) - log(y) - 2.*log(x) - (1./x) + log(lambda);
  } else if (gamma > 1.66){
    lambda = CalculateBondiLambda(gamma);
    f = 0.5*(y*y) + 1.5*pow(lambda,2./3.)*pow(x,-4./3.)*pow(y,-2./3.) - 1.5 - (1./x);
  } else {
    lambda = CalculateBondiLambda(gamma);
    f = 0.5*pow(y, 4./(gamma+1)) * pow(lambda/(x*x), 2.*(gamma-1.)/(gamma+1.)) + 
        pow(lambda/(x*x*y), 2.*(gamma-1.)/(gamma+1.))/(gamma-1.) - (1./(gamma-1.)) 
        - (1./x);
  }

 return f;  
}

/* ********************************************************************* */
double CalculateSonicPoint(double gamma)
/*!
 *********************************************************************** */
{
  if (gamma == 1.0){
    return 0.5;
  }else if (gamma > 1.66){
    return 0.;
  }else{
    return (5. - 3.*gamma)/4.;
  }
}

/* ********************************************************************* */
double *MakePoints(double start, double end, int N)
/*!
 *********************************************************************** */
{
  int i;
  double log_start = log10(start);
  double log_end   = log10(end);
  double step = (log_end-log_start)/(double)(N-1);
  
  double *x = ARRAY_1D(N, double);
  
  for (i=0; i<N; i++){
    x[i] = pow(10., log_start + step*(double)i);
  }
  
  return x;
}

/* ********************************************************************* */
int FindAlphaIndex(double x)
/*!
 *********************************************************************** */
{
  if (x < start_xbondi || x > end_xbondi) return -1;
  
  double log_start = log10(start_xbondi);
  double log_end   = log10(end_xbondi);
  double delta     = (log_end - log_start)/(double)(Nalpha-1);
  double logx = log10(x);
  
  int index = (int)((logx-log_start)/delta);
  
  if (index < 0) index = 0;
  if (index >= Nalpha-1) index = Nalpha-2;

  return index;
}

/* ********************************************************************* */
double BondiSmallExponent(double gamma)
/*!
 *********************************************************************** */
{
  double a, b, c, d;
  
  a =  0.0589527;
  b =  7.82452202;
  c =  1.53844364;
  d = -1.49882455;
  
  return d + a/(1. + exp(-b*(gamma-c)));
}

/* ********************************************************************* */
double BondiSmallCoefficient(double gamma)
/*!
 *********************************************************************** */
{
  double a, b, c;
  
  if (gamma < 1.35){
    a = -0.47932704;
    b =  0.38647506;
    return a*gamma + b;
  }else{
    a = -0.43224165;
    b =  0.17294623;
    c =  2.86715266;
    return a + b*exp(-c*(gamma-1.35));
  }
}

/* ********************************************************************* */
double BondiSolutionSmall(double x, double gamma)
/*!
 *********************************************************************** */
{
  double m = BondiSmallExponent(gamma);
  double C = BondiSmallCoefficient(gamma);
  
  return pow(10.,C)*pow(x, m);
}

/* ********************************************************************* */
double BondiSolutionLarge(double x)
/*!
 *********************************************************************** */
{
  return exp(1.0/x);
}

/* ********************************************************************* */
double GetBondiAlpha(double x, double gamma)
/*!
 *********************************************************************** */
{
  if (BondiAlphaTab == NULL){
    CreateBondiProfileTable();
  }
  
  
  if (x < start_xbondi){
    return BondiSolutionSmall(x, gamma);
  }else if (x > end_xbondi){
    return BondiSolutionLarge(x);
  }else{
    int gamma_index = GetGammaIndex(gamma);    
    int x_index = FindAlphaIndex(x);

    double x1 = BondiXTab[x_index];
    double x2 = BondiXTab[x_index+1];
    
    double y1 = BondiAlphaTab[gamma_index][x_index+1];
    double y2 = BondiAlphaTab[gamma_index][x_index+1];
    
    double y = (y1*(x2-x)/(x2-x1)) + (y2*(x-x1)/(x2-x1));
    return y;    
  }
}

/* ********************************************************************* */
double CalculateBondiHoyleRadius(double M, double v_inf, double c_inf)
/*!
 *********************************************************************** */
{
  return REDUCED_G*M/(POW2(v_inf) + POW2(c_inf));
}

/* ********************************************************************* */
double CalculateBondiHoyleAccretionRate(double M, double rho_inf, 
                                double v_inf, double c_inf, double gamma)
/*!
 *********************************************************************** */
{
  double lambda = CalculateBondiLambda(gamma);
  double r_BH = CalculateBondiHoyleRadius(M, v_inf, c_inf);
  
  return 4.*CONST_PI*rho_inf*POW2(r_BH)*sqrt(POW2(lambda*c_inf) + POW2(v_inf));

}

#undef EPS
#undef TOL
#undef MAX_ITER
