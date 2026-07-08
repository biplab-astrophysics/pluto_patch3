#include "pluto.h"

/* *************************************************************** */
void FillGhostNU(double ***u, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k;

  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];

  int *cords = grid->coord;
  int *nproc = grid->nproc;

  double *x = grid->x[IDIR];
  double *y = grid->x[JDIR];
  double *z = grid->x[KDIR];

  double *xl = grid->xl[IDIR];
  double *yl = grid->xl[JDIR];
  double *zl = grid->xl[KDIR];

  double *xr = grid->xr[IDIR];
  double *yr = grid->xr[JDIR];
  double *zr = grid->xr[KDIR];
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  double dl_fac;
  
  #if GRAV_BOUNDARY == GRAV_ISOLATED
  
  if (lbound[IDIR] != 0){
    dl_fac = (x[ibeg-1]-xl[ibeg])/(x[ibeg]-xl[ibeg]);
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        u[k][j][ibeg-1] = dl_fac*u[k][j][ibeg];
      }
    }
  }
    
  if (rbound[IDIR] != 0){
    dl_fac = (x[iend+1]-xr[iend])/(x[iend]-xr[iend]);
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        u[k][j][iend+1] = dl_fac*u[k][j][iend];
      }
    }
  }
    
  if (lbound[JDIR] != 0){
    dl_fac = (y[jbeg-1]-yl[jbeg])/(y[jbeg]-yl[jbeg]);
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        u[k][jbeg-1][i] = dl_fac*u[k][jbeg][i];
      }
    }
  }
    
  if (rbound[JDIR] != 0){
    dl_fac = (y[jend+1]-yr[jend])/(y[jend]-yr[jend]);
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        u[k][jend+1][i] = dl_fac*u[k][jend][i];
      }
    }
  }
    
  if (lbound[KDIR] != 0){
    dl_fac = (z[kbeg-1]-zl[kbeg])/(z[kbeg]-zl[kbeg]);
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        u[kbeg-1][j][i] = dl_fac*u[kbeg][j][i];
      }
    }
  }
    
  if (lbound[KDIR] != 0){
    dl_fac = (z[kend+1]-zr[kend])/(z[kend]-zr[kend]);
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        u[kend+1][j][i] = dl_fac*u[kend][j][i];
      }
    }
  }
    
  if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0)){
    for (k=kbeg; k<=kend; k++) u[k][jbeg-1][ibeg-1] = u[k][jbeg][ibeg];
  }
  if ((lbound[IDIR] !=0) && (rbound[JDIR] != 0)){
    for (k=kbeg; k<=kend; k++) u[k][jend+1][ibeg-1] = u[k][jend][ibeg];
  }
  if ((lbound[IDIR] != 0) && (lbound[KDIR] != 0)){
    for (j=jbeg; j<=jend; j++) u[kbeg-1][j][ibeg-1] = u[kbeg][j][ibeg];
  }
  if ((lbound[IDIR] != 0) && (rbound[KDIR] != 0)){
    for (j=jbeg; j<=jend; j++) u[kend+1][j][ibeg-1] = u[kend][j][ibeg];
  }
    
  if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0)){
    for (k=kbeg; k<=kend; k++) u[k][jbeg-1][iend+1] = u[k][jbeg][iend];
  }
  if ((rbound[IDIR] !=0) && (rbound[JDIR] != 0)){
    for (k=kbeg; k<=kend; k++) u[k][jend+1][iend+1] = u[k][jend][iend];
  }
  if ((rbound[IDIR] != 0) && (lbound[KDIR] != 0)){
    for (j=jbeg; j<=jend; j++) u[kbeg-1][j][iend+1] = u[kbeg][j][iend];
  }
  if ((rbound[IDIR] != 0) && (rbound[KDIR] != 0)){
    for (j=jbeg; j<=jend; j++) u[kend+1][j][iend+1] = u[kend][j][iend];
  }
    
    
  if ((lbound[JDIR] !=0) && (lbound[KDIR] !=0)){
    for (i=ibeg; i<=iend; i++) u[kbeg-1][jbeg-1][i] = u[kbeg][jbeg][i];
  }
  if ((lbound[JDIR] !=0) && (rbound[KDIR] !=0)){
    for (i=ibeg; i<=iend; i++) u[kbeg+1][jbeg-1][i] = u[kend][jbeg][i];
  }
  if ((rbound[JDIR] !=0) && (lbound[KDIR] !=0)){
    for (i=ibeg; i<=iend; i++) u[kbeg-1][jend+1][i] = u[kbeg][jend][i];
  }
  if ((rbound[JDIR] !=0) && (rbound[KDIR] !=0)){
    for (i=ibeg; i<=iend; i++) u[kend+1][jend+1][i] = u[kend][jend][i];
  }
    
  if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jbeg-1][ibeg-1] = -u[kbeg][jbeg][ibeg];
  if ((lbound[IDIR] !=0) && (rbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jend+1][ibeg-1] = -u[kbeg][jend][ibeg];
  if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jbeg-1][ibeg-1] = -u[kend][jbeg][ibeg];
  if ((lbound[IDIR] !=0) && (rbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jend+1][ibeg-1] = -u[kend][jend][ibeg];
  
  if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jbeg-1][iend+1] = -u[kbeg][jbeg][iend];
  if ((rbound[IDIR] !=0) && (rbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jend+1][iend+1] = -u[kbeg][jend][iend];
  if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jbeg-1][iend+1] = -u[kend][jbeg][iend];
  if ((rbound[IDIR] !=0) && (rbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jend+1][iend+1] = -u[kend][jend][iend];
  
  #endif
  
  #if GRAV_BOUNDARY == GRAV_PERIODIC
    int  par_dim[3] = {0, 0, 0};
    
    DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
               par_dim[1] = grid->nproc[JDIR] > 1;  ,
               par_dim[2] = grid->nproc[KDIR] > 1;)
    
    if (par_dim[IDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = u[k][j][iend];
          u[k][j][iend+1] = u[k][j][ibeg];
        }
      }
    }
    if (par_dim[JDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = u[k][jend][i];
          u[k][jend+1][i] = u[k][jbeg][i];
        }
      }
    }
    if(par_dim[KDIR] == 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = u[kend][j][i];
          u[kend+1][j][i] = u[kbeg][j][i];
        }
      }
    }
    
    if ((par_dim[IDIR] == 0) && (par_dim[JDIR] == 0)){
      for (k=kbeg; k<=kend; k++){
        u[k][jbeg-1][ibeg-1] = u[k][jend][iend];
        u[k][jbeg-1][iend+1] = u[k][jend][ibeg];
        u[k][jend+1][ibeg-1] = u[k][jbeg][iend];
        u[k][jend+1][iend+1] = u[k][jbeg][ibeg];
      }
    }
    if((par_dim[IDIR] ==0) && (par_dim[KDIR] == 0)){
      for (j=jbeg; j<=jend; j++){
        u[kbeg-1][j][ibeg-1] = u[kend][j][iend];
        u[kbeg-1][j][iend+1] = u[kend][j][ibeg];
        u[kend+1][j][ibeg-1] = u[kbeg][j][iend];
        u[kend+1][j][iend+1] = u[kbeg][j][ibeg];
      }
    }
    if ((par_dim[JDIR]==0) && (par_dim[KDIR]==0)){
      for (i=ibeg; i<=iend; i++){
        u[kbeg-1][jbeg-1][i] = u[kend][jend][i];
        u[kbeg-1][jend+1][i] = u[kend][jbeg][i];
        u[kend+1][jbeg-1][i] = u[kbeg][jend][i];
        u[kend+1][jend+1][i] = u[kbeg][jbeg][i];
      }
    }
    
    if ((par_dim[IDIR]==0) && (par_dim[JDIR]==0) && (par_dim[KDIR]==0)){
      u[kbeg-1][jbeg-1][ibeg-1] = u[kend][jend][iend];
      u[kbeg-1][jend+1][ibeg-1] = u[kend][jbeg][iend];
      u[kbeg-1][jbeg-1][iend+1] = u[kend][jend][ibeg];
      u[kbeg-1][jend+1][iend+1] = u[kend][jbeg][ibeg];
      
      u[kend+1][jbeg-1][ibeg-1] = u[kbeg][jend][iend];
      u[kend+1][jend+1][ibeg-1] = u[kbeg][jbeg][iend];
      u[kend+1][jbeg-1][iend+1] = u[kbeg][jend][ibeg];
      u[kend+1][jend+1][iend+1] = u[kbeg][jbeg][ibeg];
    }  
  
  #endif

}

/* *************************************************************** */
void RestrictionNU(double ***uc, double ***uf,
                   MGGrid *gridc, MGGrid *gridf)
/*!
 ***************************************************************** */
{
  int i, j, k;
  int fi, fj, fk;
  double xc0, yc0, zc0;
  double V, V1, V2, V3, V4, V5, V6, V7, V8;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];
  
  double *xc = gridc->x[IDIR], *xf = gridf->x[IDIR];
  double *yc = gridc->x[JDIR], *yf = gridf->x[JDIR];
  double *zc = gridc->x[KDIR], *zf = gridf->x[KDIR];
  
  #ifdef PARALLEL
  BExchange3D((char *) uf[0][0], MPI_DOUBLE, gridf);
  #endif
  
  FillGhostNU(uc, gridc);

  fk=kbegf;
  for (k=kbegc; k<=kendc; k++, fk+=2){
    fj=jbegf;
    for (j=jbegc; j<=jendc; j++, fj+=2){
      fi=ibegf;
      for (i=ibegc; i<=iendc; i++, fi+=2){
        xc0 = xc[i];
        yc0 = yc[j];
        zc0 = zc[k];
        
        V = fabs(xf[fi+1] - xf[fi]) * fabs(yf[fj+1] - yf[fj]) * (zf[fk+1] - zf[fk]);

        V1 = fabs(xf[fi]   - xc0) * fabs(yf[fj]   - yc0) * fabs(zf[fk]   - zc0);
        V2 = fabs(xf[fi+1] - xc0) * fabs(yf[fj]   - yc0) * fabs(zf[fk]   - zc0);
        V3 = fabs(xf[fi]   - xc0) * fabs(yf[fj+1] - yc0) * fabs(zf[fk]   - zc0);
        V4 = fabs(xf[fi+1] - xc0) * fabs(yf[fj+1] - yc0) * fabs(zf[fk]   - zc0);
        V5 = fabs(xf[fi]   - xc0) * fabs(yf[fj]   - yc0) * fabs(zf[fk+1] - zc0);
        V6 = fabs(xf[fi+1] - xc0) * fabs(yf[fj]   - yc0) * fabs(zf[fk+1] - zc0);
        V7 = fabs(xf[fi]   - xc0) * fabs(yf[fj+1] - yc0) * fabs(zf[fk+1] - zc0);
        V8 = fabs(xf[fi+1] - xc0) * fabs(yf[fj+1] - yc0) * fabs(zf[fk+1] - zc0);        

        uc[k][j][i] = (1./V)*(V1*uf[fk][fj][fi]      + 
                              V2*uf[fk][fj][fi+1]    + 
                              V3*uf[fk][fj+1][fi]    + 
                              V4*uf[fk][fj+1][fi+1]  +
                              V5*uf[fk+1][fj][fi]    + 
                              V6*uf[fk+1][fj][fi+1]  + 
                              V7*uf[fk+1][fj+1][fi]  + 
                              V8*uf[fk+1][fj+1][fi+1]);
      }
    }
  }
}

/* *************************************************************** */
void ProlongationNU(double ***uf, double ***uc,
                    MGGrid *gridf, MGGrid *gridc)
/*!
 ***************************************************************** */
{
  int i, j, k;
  int ci, cj, ck;
  int ii, jj, kk;
  double xf0, yf0, zf0;
  double V, V1, V2, V3, V4, V5, V6, V7, V8;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];

  double *xc = gridc->x[IDIR], *xf = gridf->x[IDIR];
  double *yc = gridc->x[JDIR], *yf = gridf->x[JDIR];
  double *zc = gridc->x[KDIR], *zf = gridf->x[KDIR];
  
  #ifdef PARALLEL
  BExchange3D((char *) uc[0][0], MPI_DOUBLE, gridc);
  #endif
  
  FillGhostNU(uc, gridc);

  
  ck = kbegc-1;
  for (k=kbegf-1; k<=kendf+1; k+=2, ck++){
    cj = jbegc-1;
    for (j=jbegf-1; j<=jendf+1; j+=2, cj++){
      ci = ibegc-1;
      for (i=ibegf-1; i<=iendf+1; i+=2, ci++){
      
        V = fabs(xc[ci+1]-xc[ci]) * fabs(yc[cj+1]-yc[cj]) * fabs(zc[ck+1]-zc[ck]);
        
        for (kk=0; kk<2; kk++){
          for (jj=0; jj<2; jj++){
            for (ii=0; ii<2; ii++){
            
              xf0 = xf[i+ii];
              yf0 = yf[j+jj];
              zf0 = zf[k+kk];
              
              V1 = fabs(xc[ci+1] - xf0) * fabs(yc[cj+1] - yf0) * fabs(zc[ck+1] - zf0);
              V2 = fabs(xc[ci]   - xf0) * fabs(yc[cj+1] - yf0) * fabs(zc[ck+1] - zf0);
              V3 = fabs(xc[ci+1] - xf0) * fabs(yc[cj]   - yf0) * fabs(zc[ck+1] - zf0);
              V4 = fabs(xc[ci]   - xf0) * fabs(yc[cj]   - yf0) * fabs(zc[ck+1] - zf0);
              V5 = fabs(xc[ci+1] - xf0) * fabs(yc[cj+1] - yf0) * fabs(zc[ck]   - zf0);
              V6 = fabs(xc[ci]   - xf0) * fabs(yc[cj+1] - yf0) * fabs(zc[ck]   - zf0);
              V7 = fabs(xc[ci+1] - xf0) * fabs(yc[cj]   - yf0) * fabs(zc[ck]   - zf0);
              V8 = fabs(xc[ci]   - xf0) * fabs(yc[cj]   - yf0) * fabs(zc[ck]   - zf0);
          
              uf[k+kk][j+jj][i+ii] = (1./V)*(V1*uc[ck][cj][ci]     + 
                                             V2*uc[ck][cj][ci+1]   + 
                                             V3*uc[ck][cj+1][ci]   + 
                                             V4*uc[ck][cj+1][ci+1] +
                                             V5*uc[ck+1][cj][ci]   + 
                                             V6*uc[ck+1][cj][ci+1] + 
                                             V7*uc[ck+1][cj+1][ci] + 
                                             V8*uc[ck+1][cj+1][ci+1]);              
            
            } // end of ii loop
          } //end of jj loop
        } //end of kk loop
      
      } //end if i loop
    } // end of j loop
  } // end of k loop
}

/* *************************************************************** */
void CalculateResidualNU(double ***u, double ***S,
                         double sT, double ***defect,
                         MGGrid *grid, double src_coeff)
/*!
 ***************************************************************** */
{
  int i, j, k;
  double delx, dely, delz;
  
  double *dxp = grid->dxp[IDIR], *dxm = grid->dxm[IDIR];
  double *dyp = grid->dxp[JDIR], *dym = grid->dxm[JDIR];
  double *dzp = grid->dxp[KDIR], *dzm = grid->dxm[KDIR];
  
  int *beg = grid->lbeg;
  int *end = grid->lend;
  
  #ifdef PARALLEL
  BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
  #endif

  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    FillGhostNU(u, grid);
  #endif
  
  ResetArray3D(defect,
               grid->np_tot[IDIR],
               grid->np_tot[JDIR],
               grid->np_tot[KDIR], double);
  
  for (k=beg[KDIR]; k<=end[KDIR]; k++){
    for (j=beg[JDIR]; j<=end[JDIR]; j++){
      for (i=beg[IDIR]; i<= end[IDIR]; i++){
        delx = 2./(dxp[i]+dxm[i]);
        dely = 2./(dyp[j]+dym[j]);
        delz = 2./(dzp[k]+dzm[k]);
        
        defect[k][j][i] = src_coeff*S[k][j][i] 
                          - delx*(((u[k][j][i+1]-u[k][j][i])/dxp[i]) - ((u[k][j][i] - u[k][j][i-1])/dxm[i]))
                          - dely*(((u[k][j+1][i]-u[k][j][i])/dyp[j]) - ((u[k][j][i] - u[k][j-1][i])/dym[j]))
                          - delz*(((u[k+1][j][i]-u[k][j][i])/dzp[k]) - ((u[k][j][i] - u[k-1][j][i])/dzm[k]));
      
      }
    }
  }
}

/* *************************************************************** */
void BoundaryReconstructNU(double ***u, BStruct boundary, MGGrid *grid)
/* *************************************************************** */
/*! 
 * Fill the cell centered values at the ghost cell from the values at the 
 * cell edges (as computed from the multipole expansion) by linear extrapolation 
 * method. For example, for the two boundaries at the start and end points of x1
 * axis,
 * \f[
 *    \Phi_{0,j,k}   = 2\Phi_{1/2,j,k} - \Phi_{1,j,k}, \\
 *    \Phi_{N+1,j,k} = 2\Phi_{N+1/2,j,k} - \Phi{N,j,k}.
 * \f]
 * where \Phi_{1/2,j,k} and \Phi_{N+1/2,j,k} are the potential values at the
 * edges of the first and last active cell in the global domain. Similar 
 * procedure is also applied for x2 and x3 dimension. This is only required 
 * for an isolated BC. For periodic BC, the ghost cell values are filled 
 * obeying periodicity.
 *
 * \param [in, out]  u         pointer to the solution array.
 * \param [in]       boundary  boundary structure containing the boundary values
 *                             of gravitational potential at the cell edges along
 *                             the physical boundary.
 * \param [in]       grid      pointer to MGGrid structure.
 *
 * \return  This fuction has no return value.
 
 *\b Reference
     - Mandal et al., 2023, ApJS, 268, 40 (Eq. 18, 19).
 *********************************************************************** */
{
  int i, j, k, m;
  int nx, ny, nz;
  double dl_fac;
  
  nx = grid->np_int[IDIR];
  ny = grid->np_int[JDIR];
  nz = grid->np_int[KDIR];
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];

  double *x = grid->x[IDIR];
  double *y = grid->x[JDIR];
  double *z = grid->x[KDIR];

  double *xl = grid->xl[IDIR];
  double *yl = grid->xl[JDIR];
  double *zl = grid->xl[KDIR];

  double *xr = grid->xr[IDIR];
  double *yr = grid->xr[JDIR];
  double *zr = grid->xr[KDIR];
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  /* For isolated boundary conditions on the gravitational potential */
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    /* x1-beg boundary */
    if (lbound[IDIR] !=0){
      dl_fac = (x[ibeg-1]-xl[ibeg])/(x[ibeg]-xl[ibeg]);
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = (1.-dl_fac)*boundary.xbound[0][k][j] + dl_fac*u[k][j][ibeg];
        }
      }
    }
    
    /* x1-end boundary */
    if (rbound[IDIR] !=0){
      dl_fac = (x[iend+1]-xr[iend])/(x[iend]-xr[iend]);
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][iend+1] = (1.-dl_fac)*boundary.xbound[1][k][j] + dl_fac*u[k][j][iend];
        }
      }
    }
  
    /* x2-beg boundary */
    if (lbound[JDIR] !=0){
      dl_fac = (y[jbeg-1]-yl[jbeg])/(y[jbeg]-yl[jbeg]);
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = (1.-dl_fac)*boundary.ybound[0][k][i] + dl_fac*u[k][jbeg][i];
        }
      }
    }
    
    /* x2-end boundary */
    if (rbound[JDIR] !=0){
      dl_fac = (y[jend+1]-yr[jend])/(y[jend]-yr[jend]);
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jend+1][i] = (1.-dl_fac)*boundary.ybound[1][k][i] + dl_fac*u[k][jend][i];
          
        }
      }
    }
    
    /* x3-beg boundary */
    if (lbound[KDIR] !=0){
      dl_fac = (z[kbeg-1]-zl[kbeg])/(z[kbeg]-zl[kbeg]);
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = (1.-dl_fac)*boundary.zbound[0][j][i] + dl_fac*u[kbeg][j][i];
        }
      }
    }
    
    /* x3-end boundary */
    if (rbound[KDIR] !=0){
      dl_fac = (z[kend+1]-zr[kend])/(z[kend]-zr[kend]);
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kend+1][j][i] = (1.-dl_fac)*boundary.zbound[1][j][i] + dl_fac*u[kend][j][i];
        }
      }
    }
  #endif
  
  /* For periodic BC */
  #if GRAV_BOUNDARY == GRAV_PERIODIC
  /* ----------------------------------------------------------------- 
     populate the ghost cells if the boundary is periodic
     but dimension is not parallely decompsed (i,e nproc[dim] == 1).
     If nproc[dim] > 1, the ghost cell values will be automatically
     updated during the boundary exchange
    ------------------------------------------------------------------ */
    int  par_dim[3] = {0, 0, 0};
    
    DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
               par_dim[1] = grid->nproc[JDIR] > 1;  ,
               par_dim[2] = grid->nproc[KDIR] > 1;)
    
    /* x1-direction */           
    if (par_dim[IDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){

          for (i=0; i<gp; i++)             u[k][j][i] = u[k][j][i+nx];
          for (i=iend+1; i<=iend+gp; i++)  u[k][j][i] = u[k][j][i-nx];
        }
      }
    }
    
    /* x2-direction */
    if (par_dim[JDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){

          for (j=0; j<gp; j++)             u[k][j][i] = u[k][j+ny][i];
          for (j=jend+1; j<=jend+gp; j++)  u[k][j][i] = u[k][j-ny][i];
        }
      }
    }
    
    /* x3-direction */
    if (par_dim[KDIR] == 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){

          for (k=0; k<gp; k++)             u[k][j][i] = u[k+nz][j][i];
          for (k=kend+1; k<=kend+gp; k++)  u[k][j][i] = u[k-nz][j][i];
        }
      }
    }
  #endif
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif  
}
