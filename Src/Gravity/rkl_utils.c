/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Implements various essential functions needed for the 
         Runge-Kutta-legendre (RKL) method based poisson solver.

  \authors A. Mandal (amandal@aip.de)
  \date    December, 2022
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"


/* ********************************************************************* */
void maximum(double x1[], double x2[], double *result, int n)
/*! 
 * Select the maximum value of two arrays with the same dimension and
 * put the values in an array.
 *
 * \param [in]       x1      first array.
 * \param [in]       x2      second array.
 * \param [in, out]  result  pointer to the return array.
 * \param [in]       n       length of the arrays.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i;
  for (i=0; i<n; i++){
    result[i] = MAX(fabs(x1[i]),fabs(x2[i]));
  }
}


/* ********************************************************************* */
int argmin(int *x, int n)
/*! 
 * Find the index of the minimun element of an given array.
 *
 * \param [in]  x  pointer to the 1D array.
 * \param [in]  n  length of the array.
 *
 * \return  Index of the minimum element.
 *********************************************************************** */
{
  int min=(x[1],x[0]);
  int min_idx;

  if (x[0]==min){
    min_idx = 0;
  }else{
    min_idx = 1;
  }
  
  int a, i;
  for (i=1; i<n; i++){
    a = MIN(x[i],min);
    if (a != min){
      min_idx = i;
    }
    min = a;
  }
  return min_idx;
}


/* ********************************************************************* */
double Pl(int l, double x)
/*! 
/*! 
 * Calculate the value of Legendre polynomial of order l at x from the
 * following recursion relation,
 * \f[
 *      P_{0}(x)   = 1, \\
 *      P_{1}(x)   = x, \\
 *    l P_{l}(x) = (2l-1)xP_{l-1}(x) - (l-1)P_{l-2}(x).
 * \f]
 *
 * \param [in]  l   order of the legendre polynomial.
 * \param [in]  x   coordibnate where the function value will be
 *                           calculated.
 *
 * \return  Value of Legendre polynomial of order l at x.
 *********************************************************************** */
{
  if (l == 0){
    return 1.;
    
  }else if (l == 1){
    return x;
    
  }else{
    double s;
    double s2 = 1.;
    double s1 = x;
    int k;
    
    for (k=2; k<=l; k++){
      s  = ((2.*(double)k-1.)/(double)k)*x*s1 - ((double)(k-1)/(double)k)*s2;
      s2 = s1;
      s1 = s;
    }
    return s;
  }
}


/* ********************************************************************* */
double eigen_value3D(int kx, int ky, int kz, int nx, int ny, int nz, 
                     double dx, double dy, double dz)
/*! 
 * Calculate the eigen value corresponding to the eigen vector with 
 * wavenumber (kx, ky, kz) of M = \nabla^2 matrix.
 *
 * \param [in]  kx  x-component of the wavenumber of the given eigen vector.
 * \param [in]  ky  y-component of the wavenumber of the given eigen vector.
 * \param [in]  kz  z-component of the wavenumber of the given eigen vector.
 * \param [in]  nx  global number of cells along x-direction.
 * \param [in]  ny  global number of cells along y-direction.
 * \param [in]  nz  global number of cells along z-direction.
 * \param [in]  dx  grid spacing along x-direction.
 * \param [in]  dy  grid spacing along y-direction.
 * \param [in]  dz  grid spacing along z-direction.
 *
 * \return  Eigen value corresponding to the eigenvector with wavenumber (kx, ky, kz).
 *
 * \b Reference
 *    - Mandal et al., 2023, ApJS, 268, 40 (Eq. A30, Appendix A).
 *********************************************************************** */
{  
  double lambda, equiline;
  
  lambda   = 2.*(pow(dx,-2.) + pow(dy,-2.) + pow(dz,-2.));
  equiline = (4./pow(dx,2.))*pow(sin((double)kx*CONST_PI/(2.*(double)nx)),2.)
           + (4./pow(dy,2.))*pow(sin((double)ky*CONST_PI/(2.*(double)ny)),2.)
           + (4./pow(dz,2.))*pow(sin((double)kz*CONST_PI/(2.*(double)nz)),2.);
  
  if (equiline>lambda){
    kx = nx - kx;
    ky = ny - ky;
    kz = nz - kz;
  }
  
  double e_M = - (4./pow(dx,2.))*pow(sin((double)kx*CONST_PI/(2.*(double)nx)),2.)
               - (4./pow(dy,2.))*pow(sin((double)ky*CONST_PI/(2.*(double)ny)),2.)
               - (4./pow(dz,2.))*pow(sin((double)kz*CONST_PI/(2.*(double)nz)),2.);
            
  
  return e_M;
}


/* ********************************************************************* */
int s_optimal_k3D(int kx, int ky, int kz, int nx, int ny, int nz, 
                  double dx, double dy, double dz)
/*! 
 * Calculate the optimal value of "s" for the eigen vector with 
 * wavenumber (kx, ky, kz).
 *
 * \param [in]  kx  x-component of the wavenumber of the given eigen vector.
 * \param [in]  ky  y-component of the wavenumber of the given eigen vector.
 * \param [in]  kz  z-component of the wavenumber of the given eigen vector.
 * \param [in]  nx  global number of cells along x-direction.
 * \param [in]  ny  global number of cells along y-direction.
 * \param [in]  nz  global number of cells along z-direction.
 * \param [in]  dx  grid spacing along x-direction.
 * \param [in]  dy  grid spacing along y-direction.
 * \param [in]  dz  grid spacing along z-direction.
 *
 * \return  Optimal value of s for the Fourier mode with wavenumber (kx, ky, kz).
 *
 * \b Reference
 *    - Mandal et al., 2023, ApJS, 268, 40 (Eq. A38, Appendix A).
 *********************************************************************** */
{  
  double w1_tau = 2./(4.*(pow(dx,-2.) + pow(dy,-2.) + pow(dz,-2.)));
  double theta = acos(1. + w1_tau*eigen_value3D(kx, ky, kz, nx, ny, nz, dx, dy, dz));
  
  return (int)(round((2.4048/theta) -0.5));
   
}


/* ********************************************************************* */
int s_optimal3D(int nx, int ny, int nz, 
                double dx, double dy, double dz, double d)
/*! 
 * Calculate the optimal values of s considering all the eigen modes
 * for a static RKL scheme, where the the number of internal stage (s) 
 * is fixed during each iteration.
 *
 * \param [in]  nx  global number of cells along x-direction.
 * \param [in]  ny  global number of cells along y-direction.
 * \param [in]  nz  global number of cells along z-direction.
 * \param [in]  dx  grid spacing along x-direction.
 * \param [in]  dy  grid spacing along y-direction.
 * \param [in]  dz  grid spacing along z-direction.
 * \param [in]  d   exponent of the tolerance (10^-d), by which
 *                  the initial error in the solution will be reduced. 
 *
 * \return  Optimal value of s considering all the Forier modes.
 *
 * \b Reference
 *    - Mandal et al., 2023, ApJS, 268, 40 (Eq. A34, Appendix A).
 *********************************************************************** */
{  
  int s_start = s_optimal_k3D(3, 3, 3, nx, ny, nz, dx, dy, dz);
  int s_end   = s_optimal_k3D(1, 1, 1, nx, ny, nz, dx, dy, dz);
  
  int n_s = s_end - s_start + 1;
  int s[n_s];
  
  
  s[0]=s_start;
  
  int m;
  for (m=1; m<n_s; m++){
    s[m] = s[m-1] + 1;
  }

  double *envlp = ARRAY_1D(n_s, double);
  for (m=0; m<n_s; m++){
    envlp[m] = 0.0;
  }
  
  double eval, eval_RKL[n_s];
  
  double w1_tau = 2./(4.*(pow(dx,-2.) + pow(dy,-2.) + pow(dz,-2.)));
  
  int kx, ky, kz, i, j, k;

  kz=1;
  for (k=0; k<3; k++){
    ky = 1;
    for (j=0; j<3; j++){
      kx = 1;
      for (i=0; i<3; i++){
        for (m=0; m<n_s; m++){
          eval = - (4./pow(dx,2.))*pow(sin((double)kx*CONST_PI/(2.*(double)nx)),2.)
                 - (4./pow(dy,2.))*pow(sin((double)ky*CONST_PI/(2.*(double)ny)),2.)
                 - (4./pow(dz,2.))*pow(sin((double)kz*CONST_PI/(2.*(double)nz)),2.);
          eval_RKL[m] = Pl(s[m],1. + w1_tau*eval);
        }
      
        maximum(eval_RKL, envlp, envlp, n_s);
        kx=kx+1;
      }
      ky=ky+1;
    }
    kz=kz+1;
  }

  int *itr_opt = ARRAY_1D(n_s,int);
  
  for (m=0; m<n_s; m++){
    itr_opt[m] = s[m]*(int)round(-d/log10(fabs(envlp[m])));
  }
  
  int min_arg = argmin(itr_opt,n_s);
  
  FreeArray1D((void *) envlp);
  FreeArray1D((void *) itr_opt);
  
  return s[min_arg];   
}


/* ********************************************************************* */
int *s_array3D(int nx, int ny, int nz, double dx, double dy, double dz)
/*! 
 * Calculate an array of s values for successive iteration using the
 * accelerated RKL scheme.
 *
 * \param [in]  nx  global number of cells along x-direction.
 * \param [in]  ny  global number of cells along y-direction.
 * \param [in]  nz  global number of cells along z-direction.
 * \param [in]  dx  grid spacing along x-direction.
 * \param [in]  dy  grid spacing along y-direction.
 * \param [in]  dz  grid spacing along z-direction.
 *
 * \return  Pointer to an array containing the the value of s for 
 *          successive iteration.
 *
 * \b Reference
 *    - Mandal et al., 2023, ApJS, 268, 40 (Appendix A.4).
 *********************************************************************** */
{
  int kx, ky, kz, l, m, m_range;
  int s, s_old;
  double per = 1.22;
  
  kx = (int)(nx/2);
  ky = (int)(ny/2);
  kz = (int)(nz/2);
  
  int s_store[kx*ky];
  
  m_range = kx*ky;
  
  s_old=0;
  l=0;
  for (m=0; m<m_range; m++){
    s = s_optimal_k3D(kx,ky,kz,nx,ny,nz,dx,dy,dz);
    if (kx>1){
      if (s==s_old){
        kx-=1;
        if (kx<1) kx = 1;
      }else{
        if (s>per*s_old){
          if ((int)round(per*s_old) != s_old){
            s = (int)round(per*s_old);
          }
        }else{
          kx-=1;
          if (kx<1) kx=1;
        }
        s_store[l]=s;
        l+=1;
      }
    }
    else if ((kx==1) && (ky>1)){
      if (s==s_old){
        ky-=1;
        if (ky<1) ky = 1;
      }else{
        if (s>per*s_old){
          if ((int)round(per*s_old) != s_old){
            s = (int)round(per*s_old);
          }
        }else{
          ky-=1;
          if (ky<1) ky=1;
        }
        s_store[l]=s;
        l+=1;
      }      
    }else if ((kx==1) && (ky==1) && (kz>1)){
      if (s==s_old){
        kz-=1;
        if (kz<1) kz = 1;
      }else{
        if (s>per*s_old){
          if ((int)round(per*s_old) != s_old){
            s = (int)round(per*s_old);
          }
        }else{
          kz-=1;
          if (kz<1) kz = 1;
        }
        s_store[l]=s;
        l+=1;
      }
    }else{
      if (s==s_old) break;
      if (s>per*s_old){
        if ((int)round(per*s_old) != s_old){
          s = (int)round(per*s_old);
        }
      }
      s_store[l] = s;
      l+=1;
    }
    s_old = s;
  }
  
  int *s_arr = (int*) malloc ((l+1)*sizeof(int));
  
  s_arr[0] = l;
  int i;
  for (i=1; i<l+1; i++){
      s_arr[i] = s_store[i-1];
  }
 
  return s_arr;
}


