/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Iterative solvers for multigrid.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */
#include "pluto.h"

/* *************************************************************** */
double MG_JacobiSolver(double ***u, double ***S,
                       double sT, MGGrid *grid,
                       BStruct boundary, double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  double res=0.0;
  double a, b;
    
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2); 
  
  dt_par = 0.99/(2.*inv_dt); 
  
  double ***v = ARRAY_3D(grid->np_tot[KDIR],
                         grid->np_tot[JDIR],
                         grid->np_tot[IDIR], double);
  
  BoundaryReconstruct(u, boundary, grid);
  
  for(k=kbeg-gp; k<=kend+gp; k++){
    for(j=jbeg-gp; j<=jend+gp; j++){
      for(i=ibeg-gp; i<=iend+gp; i++){
        v[k][j][i]=u[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    BExchange3D((char *) v[0][0], MPI_DOUBLE, grid);
  #endif
  for(k=kbeg; k<=kend; k++){
    for(j=jbeg; j<=jend; j++){
      for(i=ibeg; i<=iend; i++){

        u[k][j][i] = v[k][j][i] + (dt_par/dx2)*(v[k][j][i+1] - 2.*v[k][j][i] + v[k][j][i-1])
                                + (dt_par/dy2)*(v[k][j+1][i] - 2.*v[k][j][i] + v[k][j-1][i])
                                + (dt_par/dz2)*(v[k+1][j][i] - 2.*v[k][j][i] + v[k-1][j][i])
                                - dt_par*src_coff*(S[k][j][i]-sT);                       
        res = MAX(fabs(u[k][j][i]-v[k][j][i])/fabs(u[k][j][i]),res);
      }
    }
  }
  FreeArray3D((void ***) v);
  return res;
}

/* *************************************************************** */
double MG_GaussSeidelSolver(double ***u, double ***S,
                            double sT, MGGrid *grid,
                            BStruct boundary, double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k, jsw, lsw, ksw, m;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  double res=0.0;
  double a;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);  
  
  dt_par = 0.99/(2.*inv_dt); 
  
  ksw=1;
  for (m=0; m<2; m++){
    BoundaryReconstruct(u, boundary, grid);
    
    #ifdef PARALLEL
      BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
    #endif
    
    jsw=ksw;
    for (k=kbeg; k<=kend; k++){
      lsw=jsw;
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg-1+lsw; i<=iend; i+=2){

          a = u[k][j][i] + (dt_par/dx2)*(u[k][j][i+1] - 2.*u[k][j][i] + u[k][j][i-1])  
                         + (dt_par/dy2)*(u[k][j+1][i] - 2.*u[k][j][i] + u[k][j-1][i])  
                         + (dt_par/dz2)*(u[k+1][j][i] - 2.*u[k][j][i] + u[k-1][j][i])  
                         - dt_par*src_coff*(S[k][j][i]-sT);
        
          res        = MAX(fabs(u[k][j][i]-a)/fabs(a),res);
          u[k][j][i] = a;
        }
        lsw = 3-lsw;
      }
      jsw = 3-jsw;
    }
    ksw = 3-ksw;
  }
  return res;
}

/* *************************************************************** */
double MG_SORSolver(double ***u, double ***S,
                    double sT, MGGrid *grid,
                    BStruct boundary, double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k, jsw, lsw, ksw, m;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  double res=0.0;
  double a,b;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  int g_nx = grid->np_int_glob[IDIR];
  int g_ny = grid->np_int_glob[JDIR];
  int g_nz = grid->np_int_glob[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);
  
  dt_par = 0.6/(2.*inv_dt);
  
  #ifndef omega
    double dt    = 1./(1./(dx*dx) +
                       1./(dy*dy) +
                       1./(dz*dz));
    double rho_J = dt*(cos(CONST_PI/(g_nx))/(dx2) +
                       cos(CONST_PI/(g_ny))/(dy2) +
                       cos(CONST_PI/(g_nz))/(dz2));
    double omega = 2./(1.+sqrt(1.- rho_J*rho_J));
  #endif 
  
  ksw=1;
  for (m=0; m<2; m++){
    BoundaryReconstruct(u, boundary, grid);
    
    #ifdef PARALLEL
      BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
    #endif
    
    jsw=ksw;
    for (k=kbeg; k<=kend; k++){
      lsw=jsw;
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg-1+lsw; i<=iend; i+=2){

          a = u[k][j][i] + (dt_par/dx2)*(u[k][j][i+1] - 2.*u[k][j][i] + u[k][j][i-1])  
                         + (dt_par/dy2)*(u[k][j+1][i] - 2.*u[k][j][i] + u[k][j-1][i]) 
                         + (dt_par/dz2)*(u[k+1][j][i] - 2.*u[k][j][i] + u[k-1][j][i])  
                         - dt_par*src_coff*(S[k][j][i]-sT);
        
          b          = (1.-omega)*u[k][j][i] + omega*a;
          res        = MAX(fabs(u[k][j][i]-b)/fabs(b),res);
          u[k][j][i] = b;
        }
        lsw = 3-lsw;
      }
      jsw = 3-jsw;
    }
    ksw = 3-ksw;
  }
  return res;
}

/* *************************************************************** */
void CalculateRHS(double ***u, double ***S,
                  double sT, double ***rhs,
                  MGGrid *grid, double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k;
  double dx, dy, dz;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){

        rhs[k][j][i] = (u[k][j][i+1] + u[k][j][i-1] -2.*u[k][j][i])/(dx*dx)  
                      + (u[k][j+1][i] + u[k][j-1][i] -2.*u[k][j][i])/(dy*dy) 
                      + (u[k+1][j][i] + u[k-1][j][i] -2.*u[k][j][i])/(dz*dz) 
                      - src_coff*(S[k][j][i]-sT);
      }
    }
  }
}

/* *************************************************************** */
void CopyBoundary(double ***Y, double ***u, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i,j,k;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  for (k=kbeg-gp; k<=kend+gp; k++){
    for (j=jbeg-gp; j<=jend+gp; j++){
      for (i=0; i<gp; i++)             Y[k][j][i] = u[k][j][i];
      for (i=iend+1; i<=iend+gp; i++)  Y[k][j][i] = u[k][j][i];
    }
  }
  for (k=kbeg-gp; k<=kend+gp; k++){
    for (i=ibeg-gp; i<=iend+gp; i++){
      for (j=0; j<gp; j++)             Y[k][j][i] = u[k][j][i];
      for (j=jend+1; j<=jend+gp; j++)  Y[k][j][i] = u[k][j][i];
    }
  }
  for (j=jbeg-gp; j<=jend+gp; j++){
    for (i=ibeg-gp; i<=iend+gp; i++){
      for (k=0; k<gp; k++)             Y[k][j][i] = u[k][j][i];
      for (k=kend+1; k<=kend+gp; k++)  Y[k][j][i] = u[k][j][i];
    }
  }
}

/* *************************************************************** */
double MG_RKLSolver(double ***u, double ***S,
                    double sT, int s_RKL,
                    MGGrid *grid, BStruct boundary,
                    double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k, m;
  double mu_m, nu_m, mu_tilde_m, w1;
  double ***Y_m1, ***Y_m2, ***MY_0, ***MY_m1;
  double inv_dt, dt_par, tau, Y, res;
  double dx, dy, dz, dx2, dy2, dz2;

  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;


  BoundaryReconstruct(u, boundary, grid);
  
  Y_m1  = ARRAY_3D(grid->np_tot[KDIR],
                   grid->np_tot[JDIR],
                   grid->np_tot[IDIR], double);
  Y_m2  = ARRAY_3D(grid->np_tot[KDIR],
                   grid->np_tot[JDIR],
                   grid->np_tot[IDIR], double);
  MY_0  = ARRAY_3D(grid->np_tot[KDIR],
                   grid->np_tot[JDIR],
                   grid->np_tot[IDIR], double);
  MY_m1 = ARRAY_3D(grid->np_tot[KDIR],
                   grid->np_tot[JDIR],
                   grid->np_tot[IDIR], double);
  
  CopyBoundary(Y_m1,u,grid);
  CopyBoundary(Y_m2,u,grid);

  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);
  
  dt_par = 0.99/(2.*inv_dt);              
  
  tau = dt_par*(s_RKL*s_RKL + s_RKL)/2.;
  w1=2./(s_RKL*s_RKL + s_RKL);
  
  #ifdef PARALLEL
    BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
  #endif
  
  CalculateRHS(u, S, sT, MY_0, grid, src_coff);
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){

        Y_m1[k][j][i] = Y_m2[k][j][i] = u[k][j][i];
        Y_m2[k][j][i] = Y_m1[k][j][i];
        Y_m1[k][j][i] = Y_m2[k][j][i] + w1*tau*MY_0[k][j][i];
      }
    }
  }
  
  for (m=2; m<=s_RKL; m++){    
    mu_m=(2.*m-1.)/m; 
    nu_m=-(m-1.)/m; 
    mu_tilde_m=w1*mu_m;
    
    BoundaryReconstruct(Y_m1, boundary, grid);
    
    #ifdef PARALLEL
      BExchange3D((char *) Y_m1[0][0], MPI_DOUBLE, grid);
    #endif
    
    CalculateRHS(Y_m1,S,sT,MY_m1,grid, src_coff);
    
    for (k=kbeg; k<=kend; k++){  
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          Y             = mu_m*Y_m1[k][j][i] + nu_m*Y_m2[k][j][i];
          Y_m2[k][j][i] = Y_m1[k][j][i];
          Y_m1[k][j][i] = Y + mu_tilde_m*tau*MY_m1[k][j][i];
        }
      }
    }    
  }
  res=0.0;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        res        = MAX(fabs(u[k][j][i]-Y_m1[k][j][i])/fabs(Y_m1[k][j][i]),res);
        u[k][j][i] = Y_m1[k][j][i];
      }
    }
  } 
  FreeArray3D((void ***) Y_m1);   
  FreeArray3D((void ***) Y_m2);
  FreeArray3D((void ***) MY_0);
  FreeArray3D((void ***) MY_m1);
  
  return res;
}
