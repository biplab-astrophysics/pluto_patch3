/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Different functions needed for multigrid method.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */
#include "pluto.h"

/* *************************************************************** */
void FillGhost(double ***u, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i,j,k;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  int *cords = grid->coord;
  int *nproc = grid->nproc;
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    if (lbound[IDIR] != 0){  
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = -u[k][j][ibeg];
        }
      }
    }
    
    if (rbound[IDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][iend+1] = -u[k][j][iend];
        }
      }
    }
    
    if (lbound[JDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = -u[k][jbeg][i];
        }
      }
    }
    
    if (rbound[JDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jend+1][i] = -u[k][jend][i];
        }
      }
    }
    
    if (lbound[KDIR] != 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = -u[kbeg][j][i];
        }
      }
    }
    
    if (rbound[KDIR] != 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kend+1][j][i] = -u[kend][j][i];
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
      for (i=ibeg; i<=iend; i++) u[kend+1][jbeg-1][i] = u[kend][jbeg][i];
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
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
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
void Restriction(double ***uc, double ***uf,
                 MGGrid *gridc, MGGrid *gridf)
/*!
 ***************************************************************** */
{
  int i, j, k;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];
  
  #ifdef PARALLEL 
  BExchange3D((char *) uf[0][0], MPI_DOUBLE, gridf);
  #endif
  
  int fi, fj, fk;  

  fk=kbegf;
  for (k=kbegc; k<=kendc; k++, fk+=2){
    fj=jbegf;
    for (j=jbegc; j<=jendc; j++, fj+=2){
      fi=ibegf;
      for (i=ibegc; i<=iendc; i++, fi+=2){
        uc[k][j][i] = (1./8.)*(uf[fk][fj][fi]     + uf[fk][fj][fi+1] +
                               uf[fk][fj+1][fi]   + uf[fk][fj+1][fi+1] +
                               uf[fk+1][fj][fi]   + uf[fk+1][fj][fi+1] +
                               uf[fk+1][fj+1][fi] + uf[fk+1][fj+1][fi+1]);
      }
    }
  }
}

/* *************************************************************** */
void Prolongation(double ***uf, double ***uc,
                  MGGrid *gridf, MGGrid *gridc)
/*!
 ***************************************************************** */
{
  int i, j, k;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];
  
  #ifdef PARALLEL
    BExchange3D((char *) uc[0][0], MPI_DOUBLE, gridc);
  #endif

  FillGhost(uc, gridc);
  
  int ci, cj, ck;
  ck=kbegc-1;
  for (k=kbegf-1; k<=kendf+1; k+=2, ck++){
    cj=jbegc-1;
    for (j=jbegf-1; j<=jendf+1; j+=2, cj++){
      ci=ibegc-1;
      for (i=ibegf-1; i<=iendf+1; i+=2, ci++){
      
        uf[k][j][i]       = (1./64.)*(27.*uc[ck][cj][ci]       + 9.*uc[ck][cj][ci+1]    +
                                       9.*uc[ck][cj+1][ci]     + 9.*uc[ck+1][cj][ci]    +
                                       3.*uc[ck][cj+1][ci+1]   + 3.*uc[ck+1][cj][ci+1]  +
                                       3.*uc[ck+1][cj+1][ci]   +    uc[ck+1][cj+1][ci+1]);

        uf[k][j+1][i]     = (1./64.)*(27.*uc[ck][cj+1][ci]     + 9.*uc[ck][cj][ci]     +
                                       9.*uc[ck][cj+1][ci+1]   + 9.*uc[ck+1][cj+1][ci] +
                                       3.*uc[ck][cj][ci+1]     + 3.*uc[ck+1][cj][ci]   +
                                       3.*uc[ck+1][cj+1][ci+1] +    uc[ck+1][cj][ci+1] ) ;

        uf[k][j][i+1]     = (1./64.)*(27.*uc[ck][cj][ci+1]     + 9.*uc[ck][cj][ci]     +
                                       9.*uc[ck][cj+1][ci+1]   + 9.*uc[ck+1][cj][ci+1] +
                                       3.*uc[ck][cj+1][ci]     + 3.*uc[ck+1][cj][ci]   +
                                       3.*uc[ck+1][cj+1][ci+1] +    uc[ck+1][cj+1][ci] ) ;

        uf[k][j+1][i+1]   = (1./64.)*(27.*uc[ck][cj+1][ci+1]   + 9.*uc[ck][cj][ci+1] +
                                       9.*uc[ck][cj+1][ci]     + 9.*uc[ck+1][cj+1][ci+1] +
                                       3.*uc[ck][cj][ci]       + 3.*uc[ck+1][cj][ci+1] +
                                       3.*uc[ck+1][cj+1][ci]   +    uc[ck+1][cj][ci]) ;

        uf[k+1][j][i]     = (1./64.)*(27.*uc[ck+1][cj][ci]     + 9.*uc[ck][cj][ci] +
                                       9.*uc[ck+1][cj][ci+1]   + 9.*uc[ck+1][cj+1][ci] +
                                       3.*uc[ck][cj][ci+1]     + 3.*uc[ck][cj+1][ci] +
                                       3.*uc[ck+1][cj+1][ci+1] +    uc[ck][cj+1][ci+1]);

        uf[k+1][j+1][i]   = (1./64.)*(27.*uc[ck+1][cj+1][ci] + 9.*uc[ck][cj+1][ci]     +
                                       9.*uc[ck+1][cj][ci]   + 9.*uc[ck+1][cj+1][ci+1] +
                                       3.*uc[ck][cj][ci]     + 3.*uc[ck][cj+1][ci+1]   +
                                       3.*uc[ck+1][cj][ci+1] +    uc[ck][cj][ci+1]     );

        uf[k+1][j][i+1]   = (1./64.)*(27.*uc[ck+1][cj][ci+1] + 9.*uc[ck][cj][ci+1]     +
                                       9.*uc[ck+1][cj][ci]   + 9.*uc[ck+1][cj+1][ci+1] +
                                       3.*uc[ck][cj][ci]     + 3.*uc[ck][cj+1][ci+1]   +
                                       3.*uc[ck+1][cj+1][ci] +    uc[ck][cj+1][ci]     );

        uf[k+1][j+1][i+1] = (1./64.)*(27*uc[ck+1][cj+1][ci+1] + 9.*uc[ck][cj+1][ci+1] +
                                      9.*uc[ck+1][cj][ci+1]   + 9.*uc[ck+1][cj+1][ci] +
                                      3.*uc[ck][cj][ci+1]     + 3.*uc[ck][cj+1][ci]   +
                                      3.*uc[ck+1][cj][ci]     +    uc[ck][cj][ci]     );
      }
    }
  }
}

/* *************************************************************** */
void CalculateResidual(double ***u, double ***S,
                       double sT, double ***prev_defect,
                       MGGrid *grid, double src_coff)
/*!
 ***************************************************************** */
{
  int i, j, k;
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

  #ifdef PARALLEL
  BExchange3D((char *) u[0][0], MPI_DOUBLE, grid);
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    FillGhost(u, grid);
  #endif

  ResetArray3D(prev_defect,
               grid->np_tot[IDIR],
               grid->np_tot[JDIR],
               grid->np_tot[KDIR],
               double);
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        prev_defect[k][j][i] = src_coff*(S[k][j][i]-sT)
                             - (u[k][j][i+1] - 2.*u[k][j][i] + u[k][j][i-1])/(dx2)
                             - (u[k][j+1][i] - 2.*u[k][j][i] + u[k][j-1][i])/(dy2)
                             - (u[k+1][j][i] - 2.*u[k][j][i] + u[k-1][j][i])/(dz2);
      }
    }
  }
}

/* *************************************************************** */
void CorrectSolution(double ***u, double ***v, MGGrid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  for (k=kbeg; k<=kend; k++){  
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        u[k][j][i] = u[k][j][i] + v[k][j][i];  
      }
    }
  }
}
