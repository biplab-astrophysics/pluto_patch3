/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Different single grid solvers for gravity.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */
#include "pluto.h"

/* *************************************************************** */
void UpdatePeriodicBoundary(double ***u, int par_dim[], MGGrid *grd)
/*!
 ***************************************************************** */
{
  int i,j,k;
  int nx, ny, nz;
  
  nx = grd->np_int[IDIR];
  ny = grd->np_int[JDIR];
  nz = grd->np_int[KDIR];
  
  int gp = grd->gp;
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];
  
  if (par_dim[IDIR] == 0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (i=0; i<gp; i++)            u[k][j][i] = u[k][j][i+nx];
        for (i=iend+1; i<=iend+gp; i++) u[k][j][i] = u[k][j][i-nx]; 
      }
    }
  }
  if (par_dim[JDIR] == 0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (j=0; j<gp; j++)            u[k][j][i] = u[k][j+ny][i];
        for (j=jend+1; j<=jend+gp; j++) u[k][j][i] = u[k][j-ny][i];
      }
    }
  }
  if (par_dim[KDIR] == 0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (k=0; k<gp; k++)            u[k][j][i] = u[k+nz][j][i];
        for (k=kend+1; k<=kend+gp; k++) u[k][j][i] = u[k-nz][j][i];
      }
    }
  }
}

/* *************************************************************** */
double Jacobi3D(double ***u, double ***S, double sT, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  int  par_dim[3] = {0, 0, 0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
              par_dim[1] = grid->nproc[JDIR] > 1;  ,
              par_dim[2] = grid->nproc[KDIR] > 1;)
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2); 
  
  dt_par = 0.99/(2.*inv_dt); 
  
  double ***v = ARRAY_3D(grid->np_tot[KDIR], grid->np_tot[JDIR], grid->np_tot[IDIR], double);
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    UpdatePeriodicBoundary(u, par_dim, grid);
  #endif
  
  for(k=kbeg-gp; k<=kend+gp; k++){
    for(j=jbeg-gp; j<=jend+gp; j++){
      for(i=ibeg-gp; i<=iend+gp; i++){
        v[k][j][i] = u[k][j][i];
      }
    }
  }
  #ifdef PARALLEL
  BExchange3D((char *) v[0][0], MPI_DOUBLE, grid);
  #endif

  double res=0.0;
      
  for(k=kbeg; k<=kend; k++){
    for(j=jbeg; j<=jend; j++){
      for(i=ibeg; i<=iend; i++){
        u[k][j][i] = v[k][j][i] + (dt_par/dx2)*(v[k][j][i+1] - 2.*v[k][j][i] + v[k][j][i-1])
                                + (dt_par/dy2)*(v[k][j+1][i] - 2.*v[k][j][i] + v[k][j-1][i])
                                + (dt_par/dz2)*(v[k+1][j][i] - 2.*v[k][j][i] + v[k-1][j][i])
                                - dt_par*4.*CONST_PI*(S[k][j][i]-sT);
                                                       
        res = MAX(fabs(u[k][j][i]-v[k][j][i])/fabs(u[k][j][i]),res);
      }
    }
  }
  FreeArray3D((void ***)v);
  return res;
}

/* *************************************************************** */
double GaussSeidel3D(double ***u, double ***S, double sT, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k, jsw, lsw, ksw, m;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  double res=0.0;
  int nx, ny, nz;
  double a;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];

  int  par_dim[3] = {0, 0, 0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
             par_dim[1] = grid->nproc[JDIR] > 1;  ,
             par_dim[2] = grid->nproc[KDIR] > 1;)
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);  
  
  dt_par = 0.99/(2.*inv_dt); 
  
  ksw=1;
  for (m=0; m<2; m++){
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      UpdatePeriodicBoundary(u,par_dim,grid);
    #endif
    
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
                         - dt_par*4.*CONST_PI*(S[k][j][i]-sT);
        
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
double SOR3D(double ***u, double ***S, double sT,
             MGGrid *grid, double *omega)
/*!
 ***************************************************************** */
{
  int i, j, k, jsw, lsw, ksw, m;
  double dx, dy, dz, dx2, dy2, dz2;
  double inv_dt, dt_par;
  double res=0.0;
  int nx, ny, nz;
  double a,b;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  int g_nx = grid->np_int_glob[IDIR];
  int g_ny = grid->np_int_glob[JDIR];
  int g_nz = grid->np_int_glob[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  int  par_dim[3] = {0, 0, 0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
              par_dim[1] = grid->nproc[JDIR] > 1;  ,
              par_dim[2] = grid->nproc[KDIR] > 1;)
  
  dx2 = dx*dx; 
  dy2 = dy*dy; 
  dz2 = dz*dz;
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);
  
  dt_par = 0.99/(2.*inv_dt);
  
  ksw=1;
  for (m=0; m<2; m++){
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      UpdatePeriodicBoundary(u,par_dim,grid);
    #endif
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
                         - dt_par*4.*CONST_PI*(S[k][j][i]-sT);
        
          b          = (1.-(*omega))*u[k][j][i] + (*omega)*a;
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
void calRHS3D(double ***u, double ***S, double sT,
              double ***rhs, MGGrid *grid)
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
  
  double dx2 = dx*dx;
  double dy2 = dy*dy;
  double dz2 = dz*dz;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){ 
        rhs[k][j][i] = (u[k][j][i+1] + u[k][j][i-1] -2.*u[k][j][i])/(dx2)  
                     + (u[k][j+1][i] + u[k][j-1][i] -2.*u[k][j][i])/(dy2) 
                     + (u[k+1][j][i] + u[k-1][j][i] -2.*u[k][j][i])/(dz2) 
                     - 4.*CONST_PI*(S[k][j][i]-sT);
      }
    }
  }
}


/* *************************************************************** */
double RKL3D(double ***u, double ***Y_m1, double ***Y_m2,
             double ***MY_0, double ***MY_m1, double ***S,
             double sT, int s_RKL, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k, m, nx, ny, nz;
  double mu_m, nu_m, mu_tilde_m, w1;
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

  int par_dim[3] = {0,0,0};
    
  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
              par_dim[1] = grid->nproc[JDIR] > 1;  ,
              par_dim[2] = grid->nproc[KDIR] > 1;)
  
  inv_dt = (1./dx2) + (1./dy2) + (1./dz2);
  
  dt_par = 0.99/(2.*inv_dt);              
  
  tau = dt_par*(s_RKL*s_RKL + s_RKL)/2.;
  w1=2./(s_RKL*s_RKL + s_RKL);
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    UpdatePeriodicBoundary(u,par_dim,grid);
  #endif
  
  #ifdef PARALLEL
    BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
  #endif
  
  calRHS3D(u, S, sT, MY_0, grid);
  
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
    
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      UpdatePeriodicBoundary(Y_m1,par_dim,grid);
    #endif
    
    #ifdef PARALLEL
      BExchange3D((char *) Y_m1[0][0], MPI_DOUBLE, grid);
    #endif
    
    calRHS3D(Y_m1,S,sT,MY_m1,grid);
    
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
    for (j=ibeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        res        = MAX(fabs(u[k][j][i]-Y_m1[k][j][i])/fabs(Y_m1[k][j][i]),res);
        u[k][j][i] = Y_m1[k][j][i];
      }
    }
  } 

  return res;
}

