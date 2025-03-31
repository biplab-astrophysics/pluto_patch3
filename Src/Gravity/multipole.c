/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Multipole expansion functions for calculating isolated boundary 
         condtions for gravity.

  \authors A. Mandal (amandal@aip.de)
  \date    December, 2022
*/
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"


/* ********************************************************************* */
void UpdateMultipoleBoundary(double ***u,double ***rho, MGGrid *grid)
/*! 
 * Calculate the boundary values at the center of the first ghost cell 
 * along the physical boundaries using multipole expansion of the density 
 * field. This function only used for the isolated boundary conditions 
 * for the gravitational potential.
 *
 * The gravitation potental at a distace r is calculated as
 * \f[
 *    \Phi = -G\sum_{l=0}^{l_max} \frac{Q_{l0,C} (r)}{r^{l+1}} P_{l0}(cos\theta)
 *           -2G\sum_{l=1}^{lmax} \sum_{m=1}^{l} [Q_{lm,C} cos(m\phi) + Q_{lm,S} sin(m\phi)]*
 *           \frac{P_{lm}(cos\theta)}{r^{r+1}}
 *           
 *    \qquad {\rm where} \qquad
 *    Q_{lm,C} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') cos(m\phi'), \\
 *    Q_{lm,S} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') sin(m\phi').
 *
 * \param [in, out]  u     pointer to the solution array.
 * \param [in]       rho   pointer to the density array.
 * \param [in]       grid  pointer to the MGGrid structure.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{  
  double x1cm, x2cm, x3cm;
  
  /* calculate the center of mass */
  CalculateCOM(rho, grid, &x1cm, &x2cm, &x3cm);
  
  int l, m, lmax;
  
  #ifdef MP_LMAX
    lmax = MP_LMAX;
  #else
    lmax = 4;
  #endif
  
  int lm_size = (lmax+1)*(lmax+2)/2;

  /* ------------------------------------------------------------------------
     Arrays to store the moments. The arrays store the values of moments 
     in the ascending order of (l,m) pair, i.e, the array elements corrospond
     to the moments for (0,0), (1,0), (1,1), (2,0), (2,1), (2,2) .... 
     ------------------------------------------------------------------------ */  
  double *Qlm_C = ARRAY_1D(lm_size, double);
  double *Qlm_S = ARRAY_1D(lm_size, double);
  
  /* Caclucate the moments */
  CalculateMoments(rho, grid, lmax, x1cm, x2cm, x3cm, Qlm_C, Qlm_S);

  /* update the x1 boundary */
  update_x1(u, grid, lmax, x1cm, x2cm, x3cm, Qlm_C, Qlm_S);
  
  /* update the x2 boundary */
  update_x2(u, grid, lmax, x1cm, x2cm, x3cm, Qlm_C, Qlm_S);
  
  /* update the x3 boundary */
  update_x3(u, grid, lmax, x1cm, x2cm, x3cm, Qlm_C, Qlm_S);

  FreeArray1D((void *) Qlm_C);
  FreeArray1D((void *) Qlm_S);  

  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
}


/* ********************************************************************* */
void CalculateCOM(double ***rho, MGGrid *grd, double *x1cm, double *x2cm, double *x3cm)
/*! 
 * Calculate the centre of mass for a given density distribution.
 *
 * \param [in]      rho    pointer to the density array.
 * \param [in]      grd    pointer to the MGGrid structure.
 * \param [in, out] x1cm   pointer to the x1-component of COM.
 * \param [in, out] x2cm   pointer to the x2-component of COM.
 * \param [in, out] x3cm   pointer to the x3-component of COM.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i,j,k;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];
  
  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];
  
  double ***dvol = grd->dV;
  
  double sum_denox=0.0, sum_denoy=0.0, sum_denoz=0.0, sum_nu=0.0;
  

  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        sum_denox += rho[k][j][i]*x1[i]*dvol[k][j][i];
        sum_denoy += rho[k][j][i]*x2[j]*dvol[k][j][i];
        sum_denoz += rho[k][j][i]*x3[k]*dvol[k][j][i];
        sum_nu    += rho[k][j][i]*dvol[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &sum_denox, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_denoy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_denoz, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &sum_nu, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  *x1cm = sum_denox/sum_nu;
  *x2cm = sum_denoy/sum_nu;
  *x3cm = sum_denoz/sum_nu;
}


/* ********************************************************************* */
void CalculateMoments(double ***rho, MGGrid *grd, int lmax, 
                      double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S)
/*! 
 * Calculate the multipole moments of the given density distribution.
 * The cosine (even) and sin (odd) terms of the multipole moments are given as,
 * \f[
 *    Q_{lm,C} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') cos(m\phi'), \\
 *    Q_{lm,S} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') sin(m\phi').
 * \f]
 *
 * \param [in]       rho    pointer to the density array.
 * \param [in]       grd    pointer to the MGGrid structure.
 * \param [in]       lmax   maximum value of l for the multipole expansion.
 * \param [in]       x1cm   x1-component of COM.
 * \param [in]       x2cm   x2-component of COM.
 * \param [in]       x3cm   x3-component of COM.
 * \param [in, out]  Qlm_C  pointer to an array where the cosine terms of the
                            moments will be stored.
 * \param [in, out]  Qlm_S  pointer to an array where the sin terms of the
                            moments will be stored.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{  
  int    i,j,k,l,m;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];

  double ***dvol = grd->dV;

  int    lm_size = (lmax+1)*(lmax+2)/2;
  int    idx, idx1, idx2;

  double r, phi, costh;
  double qlm_c, qlm_s;

  double ***r_arr     = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);
                                 
  double ***costh_arr = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);
                                 
  double ***phi_arr   = ARRAY_3D(grd->np_tot[KDIR], 
                                 grd->np_tot[JDIR], 
                                 grd->np_tot[IDIR], double);

  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        r_arr[k][j][i]     = sqrt(POW2(x1[i]-x1cm) + POW2(x2[j]-x2cm) + POW2(x3[k]-x3cm));
        costh_arr[k][j][i] = (x3[k]-x3cm)/r_arr[k][j][i];
    
        phi              = atan2(x2[j]-x2cm,x1[i]-x1cm);
        phi              = phi<0.0 ? phi + 2.*CONST_PI : phi;
        phi_arr[k][j][i] = phi;
      }
    }
  }

  double assLegPoly1=0., assLegPoly2=0.;

  double ****assLegPoly = ARRAY_4D(lm_size, 
                                   grd->np_tot[KDIR], 
                                   grd->np_tot[JDIR], 
                                   grd->np_tot[IDIR], double);

  for (l=0; l<=lmax; l++){
    for (m=0; m<=l; m++){
      qlm_c = 0.0;
      qlm_s = 0.0;

      idx = (l*(l+1)/2)+m;
      idx1 = (l*(l-1)/2)+m;
      idx2 = ((l-1)*(l-2)/2)+m;

      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          for (i=ibeg; i<=iend; i++){
            r     = r_arr[k][j][i];
            costh = costh_arr[k][j][i];

            if (l-m>=2){
              assLegPoly1 = assLegPoly[idx1][k][j][i];
              assLegPoly2 = assLegPoly[idx2][k][j][i];
            }
            assLegPoly[idx][k][j][i] = calassocLegPolyLM(l,m,assLegPoly1,assLegPoly2,costh);
        
            phi = phi_arr[k][j][i];


            qlm_c += assLegPoly[idx][k][j][i]*cos(m*phi)*pow(r,l)*rho[k][j][i]*dvol[k][j][i];
            
            qlm_s += assLegPoly[idx][k][j][i]*sin(m*phi)*pow(r,l)*rho[k][j][i]*dvol[k][j][i];
          }
        }
      }
      
      qlm_c = ((double)factorial(l-m)/(double)factorial(l+m))*qlm_c;

      if (m!=0) qlm_c = 2.*qlm_c;

      qlm_s = 2.*((double)factorial(l-m)/(double)factorial(l+m))*qlm_s;

      Qlm_C[idx] = qlm_c;
      Qlm_S[idx] = qlm_s;

    }
  }
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, Qlm_C, lm_size, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, Qlm_S, lm_size, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif

  FreeArray4D((void ****) assLegPoly);
  FreeArray3D((void ***) r_arr);
  FreeArray3D((void ***) costh_arr);
  FreeArray3D((void ***) phi_arr);

}


/* ********************************************************************* */
long long factorial(int n)
/*! 
 * Calculate the value of factorial of a given integer.
 *
 * \param [in]  n  integer value.
 *
 * \return  Value of factorial for the given integer.
 *********************************************************************** */
{
  if (n<=1) return 1;
  return n*factorial(n-1);
}


/* ********************************************************************* */
long long double_factorial(int n)
/*! 
 * Calculate the value of double factorial of a given integer.
 *
 * \param [in]  n  integer value.
 *
 * \return  Value of double factorial for the given integer.
 *********************************************************************** */

{
  if (n <= 0) return 1; // Base case
  return n * double_factorial(n - 2);
}




/* ********************************************************************* */
double calLegPolyL(int l, double x)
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
  int i;
  double P_l[l+1];
    
  P_l[0]=1.0; P_l[1]=x;
    
  if (l==0){
    return P_l[0];

  }else if (l==1){
    return P_l[1];

  }else{
    for (i=2; i<l+1; i++){
      P_l[i] = ((double)(2*i-1)*x*P_l[i-1]-(double)(i-1)*P_l[i-2])/(double)i;
    }
    return P_l[l];
  }
}


/* ********************************************************************* */
double P_mm(int m, double x)
/*! 
 * Calculate the value of the associated Legendre polynomial at x 
 * analytically if the order and degree are the same from the folowwing
 * equation.
 * \f[
 *    P_{m,m}(x) = (-1)^m (2m-1)!! (1-x^2)^{m/2}
 * \f]
 *
 * \param [in]  m   degree/order of associated legendre polynomial.
 * \param [in]  x   coordibnate where the function value will be
 *                  calculated.
 *
 * \return  Value of P_{m,m} at x.
 *********************************************************************** */
{
  if (m==0){
    return 1.0;
    
  }else{
    return pow(-1,m)*(double)double_factorial(2*m-1)*pow(1.0-x*x,(double)m/2);
  }
}


/* ********************************************************************* */
double calassocLegPolyLM(int l, int m, double assLegPoly1, double assLegPoly2, double x)
/*! 
 * Calculate the value of associated Legendre polynomial P_{l,m}(x).
 * The function uses the following recursion relations.
 * \f[
 *    (l-m) P_{l,m}(x) = x*(2l-1)P_{l-1,m}(x) - (l+m-1)*P_{l-2,m}(x) 
 *                       \qquad {\rm if} \quad l-m \gtrequal 2}, \\
 *    P_{l,m}(x) = x*(2m+1)P_{m,m}(x) \qquad {\rm if} \quad l = m+1, \\
 *    P_{l,m}(x) = P_{m,m}(x) \qquad {\rm if} \quad l = m.
 * \f]
 *
 *
 * \param [in]  l            degree of the associated Legendre polynomial.
 * \param [in]  m            order of the associated Legendre polynomial.
 * \param [in]  x            coordibnate where the function value will be
 *                           calculated.
 * \param [in]  assLegPoly1  value of P_{l-1,m} at x.
 * \param [in]  assLegPoly2  value of P_{l-2,m} at x.
 *
 * \return  Value of the associated Legendre polynomial of order (l,m) at x.
 *********************************************************************** */
{
  double assLegPoly;
  
  if (l == m){
    return P_mm(m,x);
    
  }else if (l == m+1){
    return x*(double)(2*m+1)*P_mm(m,x);
    
  }else{
    assLegPoly = (x*(double)(2.*l-1)*assLegPoly1 - (double)(l+m-1)*assLegPoly2)/(double)(l-m);
    return assLegPoly;
  }
}


/* ********************************************************************* */
void update_x3(double ***u, MGGrid *grd, int lmax, 
               double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S)
/*! 
 * Update the cell-centered ghost cell values of the solution of the Poisson
 * equation along x3-direction, using multipole expansion of the density
 * field.
 * The gravitation potental at a distace r is calculated as
 * \f[
 *    \Phi = -G\sum_{l=0}^{l_max} \frac{Q_{l0,C} (r)}{r^{l+1}} P_{l0}(cos\theta)
 *           -2G\sum_{l=1}^{lmax} \sum_{m=1}^{l} [Q_{lm,C} cos(m\phi) + Q_{lm,S} sin(m\phi)]*
 *           \frac{P_{lm}(cos\theta)}{r^{r+1}}
 * \f]
 * where P_{lm}(cos\theta) are the associated Legendre Polynomials. Qlm_C and Qlm_S
 * are the multipole moments containing cosine and sine terms, respectively.
 *
 * \param [in, out] u      pointer to the solution array.
 * \param [in]      grd    pointer to the MGGrid structure.
 * \param [in]      lmax   maximum value of l for the multipole expansion.
 * \param [in]      x1cm   x1-component of COM.
 * \param [in]      x2cm   x2-component of COM.
 * \param [in]      x3cm   x3-component of COM.
 * \param [in]      Qlm_C  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 * \param [in]      Qlm_S  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 *
 * \return  This function has no return value.
 *
 *\b Reference
 *   - Mandal et al., 2021, MNRAS, 508, 4 (Eq. C5, Appendix C).
 *********************************************************************** */
{
  int    i,j,k,l,m;
  double r, costh, phi;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];
  
  int *lbound = grd->lbound;
  int *rbound = grd->rbound;
  
  int lm_size = (lmax+1)*(lmax+2)/2;

  double assLegPoly1, assLegPoly2;
  int    idx, idx1, idx2;

  double *assLegPoly = ARRAY_1D(lm_size, double);

  double pot;  

  /* x3-beg boundary */
  if (lbound[KDIR] !=0){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        r     = sqrt(POW2(x3[kbeg-1]-x3cm) + POW2(x2[j]-x2cm) + POW2(x1[i]-x1cm));
        costh = (x3[kbeg-1]-x3cm)/r;

        phi = atan2(x2[j]-x2cm, x1[i]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        u[kbeg-1][j][i] = pot;
      }
    }
  }
  
  /* x3-end boundary */
  if (rbound[KDIR] !=0 ){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        r     = sqrt(POW2(x3[kend+1]-x3cm) + POW2(x2[j]-x2cm) + POW2(x1[i]-x1cm));
        costh = (x3[kend+1]-x3cm)/r;

        phi = atan2(x2[j]-x2cm, x1[i]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        u[kend+1][j][i] = pot;
      }
    }
  }

  FreeArray1D((void *) assLegPoly);

}


/* ********************************************************************* */
void update_x2(double ***u, MGGrid *grd, int lmax, 
               double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S)
/*! 
 * Update the cell-centered ghost cell values of the solution of the Poisson
 * equation along x2-direction, using multipole expansion of the density
 * field.
 * The gravitation potental at a distace r is calculated as
 * \f[
 *    \Phi = -G\sum_{l=0}^{l_max} \frac{Q_{l0,C} (r)}{r^{l+1}} P_{l0}(cos\theta)
 *           -2G\sum_{l=1}^{lmax} \sum_{m=1}^{l} [Q_{lm,C} cos(m\phi) + Q_{lm,S} sin(m\phi)]*
 *           \frac{P_{lm}(cos\theta)}{r^{r+1}}
 * \f]
 * where P_{lm}(cos\theta) are the associated Legendre Polynomials. Qlm_C and Qlm_S
 * are the multipole moments containing cosine and sine terms, respectively.
 *
 * \param [in, out] u      pointer to the solution array.
 * \param [in]      grd    pointer to the MGGrid structure.
 * \param [in]      lmax   maximum value of l for the multipole expansion.
 * \param [in]      x1cm   x1-component of COM.
 * \param [in]      x2cm   x2-component of COM.
 * \param [in]      x3cm   x3-component of COM.
 * \param [in]      Qlm_C  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 * \param [in]      Qlm_S  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 *
 * \return  This function has no return value.
 *
 *\b Reference
 *   - Mandal et al., 2021, MNRAS, 508, 4 (Eq. C5, Appendix C).
 *********************************************************************** */
{ 
  int    i,j,k,l,m;
  double r, costh, phi;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];
  
  int *lbound = grd->lbound;
  int *rbound = grd->rbound;
  
  int lm_size = (lmax+1)*(lmax+2)/2;

  double assLegPoly1, assLegPoly2;
  int    idx, idx1, idx2;

  double *assLegPoly = ARRAY_1D(lm_size, double);

  double pot;
  
  /* x2-beg boundary */
  if (lbound[JDIR] !=0 ){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        r     = sqrt(POW2(x3[k]-x3cm) + POW2(x2[jbeg-1]-x2cm) + POW2(x1[i]-x1cm));
        costh = (x3[k]-x3cm)/r;

        phi = atan2(x2[jbeg-1]-x2cm, x1[i]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) +
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        
        u[k][jbeg-1][i] = pot;
      }
    }
  }
  
  /* x2-end boundary */
  if (rbound[JDIR] !=0 ){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        r     = sqrt(POW2(x3[k]-x3cm) + POW2(x2[jend+1]-x2cm) + POW2(x1[i]-x1cm));
        costh = (x3[k]-x3cm)/r;

        phi = atan2(x2[jend+1]-x2cm, x1[i]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) +
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        u[k][jend+1][i] = pot;
      }
    }
  }
  FreeArray1D((void *) assLegPoly);
}


/* ********************************************************************* */
void update_x1(double ***u, MGGrid *grd, int lmax, 
               double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S)
/*! 
 * Update the cell-centered ghost cell values of the solution of the Poisson
 * equation along x1-direction, using multipole expansion of the density
 * field.
 * The gravitation potental at a distace r is calculated as
 * \f[
 *    \Phi = -G\sum_{l=0}^{l_max} \frac{Q_{l0,C} (r)}{r^{l+1}} P_{l0}(cos\theta)
 *           -2G\sum_{l=1}^{lmax} \sum_{m=1}^{l} [Q_{lm,C} cos(m\phi) + Q_{lm,S} sin(m\phi)]*
 *           \frac{P_{lm}(cos\theta)}{r^{r+1}}
 * \f]
 * where P_{lm}(cos\theta) are the associated Legendre Polynomials. Qlm_C and Qlm_S
 * are the multipole moments containing cosine and sine terms, respectively.
 *
 * \param [in, out] u      pointer to the solution array.
 * \param [in]      grd    pointer to the MGGrid structure.
 * \param [in]      lmax   maximum value of l for the multipole expansion.
 * \param [in]      x1cm   x1-component of COM.
 * \param [in]      x2cm   x2-component of COM.
 * \param [in]      x3cm   x3-component of COM.
 * \param [in]      Qlm_C  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 * \param [in]      Qlm_S  pointer to the array containing the cosine terms
 *                         of the multipole moments.
 *
 * \return  This function has no return value.
 *
 *\b Reference
 *   - Mandal et al., 2021, MNRAS, 508, 4 (Eq. C5, Appendix C).
 *********************************************************************** */
{
  int    i,j,k,l,m;
  double r, costh, phi;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  double *x1 = grd->x[IDIR];
  double *x2 = grd->x[JDIR];
  double *x3 = grd->x[KDIR];
  
  int *lbound = grd->lbound;
  int *rbound = grd->rbound;
  
  int lm_size = (lmax+1)*(lmax+2)/2;

  double assLegPoly1, assLegPoly2;
  int    idx, idx1, idx2;

  double *assLegPoly = ARRAY_1D(lm_size, double);

  double pot;
  
  /* x1-beg boundary */
  if (lbound[IDIR] != 0){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        r     = sqrt(POW2(x3[k]-x3cm) + POW2(x2[j]-x2cm) + POW2(x1[ibeg-1]-x1cm));
        costh = (x3[k]-x3cm)/r;

        phi = atan2(x2[j]-x2cm, x1[ibeg-1]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) +
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        u[k][j][ibeg-1] = pot;
      }
    }
  }
  
  /* x1-end boundary */
  if (rbound[IDIR] != 0){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        r     = sqrt(POW2(x3[k]-x3cm) + POW2(x2[j]-x2cm) + POW2(x1[iend+1]-x1cm));
        costh = (x3[k]-x3cm)/r;

        phi = atan2(x2[j]-x2cm, x1[iend+1]-x1cm);
        phi = phi<0.0 ? phi +2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
            idx = (l*(l+1)/2)+m;
            idx1 = (l*(l-1)/2)+m;
            idx2 = ((l-1)*(l-2)/2)+m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) +
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        u[k][j][iend+1] = pot;
      }
    }
  }
  FreeArray1D((void *) assLegPoly);
}
