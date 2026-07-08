#include "pluto.h"

/* *************************************************************** */
double MG_GaussSeidelSolverNU(double ***u, double ***f,
                              double sT, MGGrid *grid,
                              BStruct bound,
                              double src_coeff)
/*!
 ***************************************************************** */
{
  int i, j, k, m;
  int isw, jsw, ksw;
  int ibeg, jbeg, kbeg;
  int iend, jend, kend;
  double delta, deltax, deltay, deltaz;
  double a, res;
  
  ibeg = grid->lbeg[IDIR]; iend = grid->lend[IDIR];
  jbeg = grid->lbeg[JDIR]; jend = grid->lend[JDIR];
  kbeg = grid->lbeg[KDIR]; kend = grid->lend[KDIR];
  
  double *dxp = grid->dxp[IDIR];
  double *dyp = grid->dxp[JDIR];
  double *dzp = grid->dxp[KDIR];

  double *dxm = grid->dxm[IDIR];
  double *dym = grid->dxm[JDIR];
  double *dzm = grid->dxm[KDIR];
  
  ksw = 1;
  res = 0.;
  for (m=0; m<2; m++){
    BoundaryReconstructNU(u, bound, grid);
    #ifdef PARALLEL
    BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
    #endif
  
    jsw = ksw;
    for (k=kbeg; k<=kend; k++){
      isw = jsw;
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg-1+isw; i<=iend; i+=2){
          delta = (1./(dxp[i]*dxm[i])) +
                  (1./(dyp[j]*dym[j])) +
                  (1./(dzp[k]*dzm[k]));
          
          deltax = 1./(dxp[i]+dxm[i]);
          deltay = 1./(dyp[j]+dym[j]);
          deltaz = 1./(dzp[k]+dzm[k]);
          
          a = (deltax/delta)*((u[k][j][i+1]/dxp[i]) + (u[k][j][i-1]/dxm[i])) +
              (deltay/delta)*((u[k][j+1][i]/dyp[j]) + (u[k][j-1][i]/dym[j])) + 
              (deltaz/delta)*((u[k+1][j][i]/dzp[k]) + (u[k-1][j][i]/dzm[k])) -
              (0.5*src_coeff/delta)*(f[k][j][i]-sT);
        
          res = MAX(res,fabs(u[k][j][i]-a)/fabs(a));
          u[k][j][i] = a;
        }
        isw = 3-isw;
      }
      jsw = 3-jsw;
    }
    ksw = 3-ksw;
  }
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &res, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif
  return res;
}

/* *************************************************************** */
double MG_SORSolverNU(double ***u, double ***f,
                      double sT, MGGrid *grid,
                      BStruct bound, double omega,
                      double src_coeff)
/*!
 ***************************************************************** */
{
  int i, j, k, m;
  int isw, jsw, ksw;
  int ibeg, jbeg, kbeg;
  int iend, jend, kend;
  double delta, deltax, deltay, deltaz;
  double a, b, res;
  
  ibeg = grid->lbeg[IDIR]; iend = grid->lend[IDIR];
  jbeg = grid->lbeg[JDIR]; jend = grid->lend[JDIR];
  kbeg = grid->lbeg[KDIR]; kend = grid->lend[KDIR];
  
  double *dxp = grid->dxp[IDIR];
  double *dyp = grid->dxp[JDIR];
  double *dzp = grid->dxp[KDIR];

  double *dxm = grid->dxm[IDIR];
  double *dym = grid->dxm[JDIR];
  double *dzm = grid->dxm[KDIR];
  
  ksw = 1;
  res = 0.;
  for (m=0; m<2; m++){
    BoundaryReconstructNU(u, bound, grid);
    #ifdef PARALLEL
    BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
    #endif
  
    jsw = ksw;
    for (k = kbeg; k <= kend; k++){
      isw = jsw;
      for (j = jbeg; j <= jend; j++){
        for (i = ibeg - 1 + isw; i <= iend; i+=2){         
          delta = (1./(dxp[i]*dxm[i])) +
                  (1./(dyp[j]*dym[j])) +
                  (1./(dzp[k]*dzm[k]));
          
          deltax = 1./(dxp[i] + dxm[i]);
          deltay = 1./(dyp[j] + dym[j]);
          deltaz = 1./(dzp[k] + dzm[k]);

          a = (deltax/delta)*((u[k][j][i+1]/dxp[i]) + (u[k][j][i-1]/dxm[i])) +
              (deltay/delta)*((u[k][j+1][i]/dyp[j]) + (u[k][j-1][i]/dym[j])) + 
              (deltaz/delta)*((u[k+1][j][i]/dzp[k]) + (u[k-1][j][i]/dzm[k])) -
              (0.5*src_coeff/delta)*(f[k][j][i]-sT);
        
          b = omega*a + (1.-omega)*u[k][j][i];
          res = MAX(res,fabs(u[k][j][i]-b));
          u[k][j][i] = b;
        }
        isw = 3-isw;
      }
      jsw = 3-jsw;
    }
    ksw = 3-ksw;
  }
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &res, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif

  return res;
}
