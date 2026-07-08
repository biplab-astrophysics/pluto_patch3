#include "pluto.h"

#if GEOMETRY == CARTESIAN

/* *************************************************************** */
void CalculateGravAccelerationCart(Data *d, MGGrid *grd)
/*!
 ***************************************************************** */
{
  int    i, j, k, dir;
  int    par_dim[3];
  int    uniform = 1;

  DIM_EXPAND(par_dim[0] = grd->nproc[IDIR] > 1;  ,
             par_dim[1] = grd->nproc[JDIR] > 1;  ,
             par_dim[2] = grd->nproc[KDIR] > 1;)

  #ifdef PARALLEL
  AL_Exchange_dim((char *) d->Gpot[0][0], par_dim, SZ);
  #endif

  double ***pot = d->Gpot;
  double **dx   = grd->dx;
  double *x     = grd->x[IDIR];
  double *y     = grd->x[JDIR];
  double *z     = grd->x[KDIR];

  double *dxp = grd->dxp[IDIR];
  double *dxm = grd->dxm[IDIR];

  double *dyp = grd->dxp[JDIR];
  double *dym = grd->dxm[JDIR];

  double *dzp = grd->dxp[KDIR];
  double *dzm = grd->dxm[KDIR];

  uniform = grd->uniform;

  if (uniform){
    if (grd->ngh[IDIR]>=3){ /* higher order derivative if enough ghost points are there */
      for (k=KBEG-1; k<=KEND+1; k++){
        for (j=JBEG-1; j<=JEND+1; j++){
          for (i=IBEG-1; i<=IEND+1; i++){
            d->acc_g[IDIR][k][j][i] = -((2./3.)*(pot[k][j][i+1] - pot[k][j][i-1])
                                      - (1./12.)*(pot[k][j][i+2] - pot[k][j][i-2]))/dx[IDIR][i];
            d->acc_g[JDIR][k][j][i] = -((2./3.)*(pot[k][j+1][i] - pot[k][j-1][i])
                                      - (1./12.)*(pot[k][j+2][i] - pot[k][j-2][i]))/dx[JDIR][j];
            d->acc_g[KDIR][k][j][i] = -((2./3.)*(pot[k+1][j][i] - pot[k-1][j][i])
                                      - (1./12.)*(pot[k+2][j][i] - pot[k-2][j][i]))/dx[KDIR][k];
          }
        }
      }
    }else{
      for (k=KBEG-1; k<=KEND+1; k++){ /*first order derivative */
        for (j=JBEG-1; j<=JEND+1; j++){
          for (i=IBEG-1; i<=IEND+1; i++){
            d->acc_g[IDIR][k][j][i] = -0.5*(pot[k][j][i+1] - pot[k][j][i-1])/dx[IDIR][i];
            d->acc_g[JDIR][k][j][i] = -0.5*(pot[k][j+1][i] - pot[k][j-1][i])/dx[JDIR][j];
            d->acc_g[KDIR][k][j][i] = -0.5*(pot[k+1][j][i] - pot[k-1][j][i])/dx[KDIR][k];
          }
        }
      }
    }
  }else{
    // If grid is not uniform

    for (k=KBEG-1; k<= KEND+1; k++){
      for (j=JBEG-1; j<= JEND+1; j++){
        for (i=IBEG-1; i<= IEND+1; i++){
          if (i>=IBEG && i<=IEND)
            d->acc_g[IDIR][k][j][i] = -( POW2(dxm[i])                *pot[k][j][i+1] -
                                        (POW2(dxm[i]) - POW2(dxp[i]))*pot[k][j][i] -
                                         POW2(dxp[i])                *pot[k][j][i-1])/
                                       (dxp[i]*dxm[i]*(dxp[i] + dxm[i]));


          if (j>=JBEG && j<=JEND)
            d->acc_g[JDIR][k][j][i] = -( POW2(dym[j])              *pot[k][j+1][i] -
                                        (POW2(dym[j])-POW2(dyp[j]))*pot[k][j][i] -
                                         POW2(dyp[j])              *pot[k][j-1][i])/
                                        (dyp[j]*dym[j]*(dyp[j] + dym[j]));


          if (k>=KBEG && k<=KEND)
            d->acc_g[KDIR][k][j][i] = -( POW2(dzm[k])                *pot[k+1][j][i] -
                                        (POW2(dzm[k]) - POW2(dzp[k]))*pot[k][j][i] -
                                        POW2(dzp[k])                 *pot[k-1][j][i])/
                                        (dzp[k]*dzm[k]*(dzp[k] + dzm[k]));
        }
      }
    }
  }

  DIM_EXPAND(par_dim[0] = grd->nproc[IDIR] > 1;  ,
             par_dim[1] = grd->nproc[JDIR] > 1;  ,
             par_dim[2] = grd->nproc[KDIR] > 1;)
  #ifdef PARALLEL
  DIM_LOOP(dir) AL_Exchange_dim ((char *)d->acc_g[dir][0][0], par_dim, SZ);
  #endif

  // if grid is not uniform calculate the accleration at the ghost point at the
  // physical boundary using forward and backward derivative
  if (!uniform){
    if (grd->lbound[IDIR] != 0){
      for (k=KBEG; k<=KEND; k++){
        for (j=JBEG; j<=JEND; j++){
          d->acc_g[IDIR][k][j][IBEG-1] = -(POW2(dxp[IBEG] + dxm[IBEG])*(pot[k][j][IBEG]   - pot[k][j][IBEG-1]) -
                                           POW2(dxm[IBEG])            *(pot[k][j][IBEG+1] - pot[k][j][IBEG-1]))/
                                          (dxm[IBEG]*dxp[IBEG]*(dxm[IBEG] + dxp[IBEG]));
        }
      }
    }

    if (grd->rbound[IDIR] != 0){
      for (k=KBEG; k<=KEND; k++){
        for (j=JBEG; j<=JEND; j++){
          d->acc_g[IDIR][k][j][IEND+1] = -(POW2(dxp[IEND])            *(pot[k][j][IEND-1] - pot[k][j][IEND+1]) -
                                           POW2(dxp[IEND] + dxm[IEND])*(pot[k][j][IEND]   - pot[k][j][IEND+1]))/
                                          (dxm[IEND]*dxp[IEND]*(dxm[IEND] + dxp[IEND]));
        }
      }
    }

    if (grd->lbound[JDIR] != 0){
      for (k=KBEG; k<=KEND; k++){
        for (i=IBEG; i<=IEND; i++){
          d->acc_g[JDIR][k][JBEG-1][i] = -(POW2(dyp[JBEG] + dym[JBEG])*(pot[k][JBEG][i]   - pot[k][JBEG-1][i]) -
                                           POW2(dym[JBEG])            *(pot[k][JBEG+1][i] - pot[k][JBEG-1][i]))/
                                          (dym[JBEG]*dyp[JBEG]*(dym[JBEG] + dyp[JBEG]));
        }
      }
    }

    if (grd->rbound[JDIR] != 0){
      for (k=KBEG; k<=KEND; k++){
        for (i=IBEG; i<=IEND; i++){
          d->acc_g[JDIR][k][JEND+1][i] = -(POW2(dyp[JEND])            *(pot[k][JEND-1][i] - pot[k][JEND+1][i]) -
                                           POW2(dyp[JEND] + dym[JEND])*(pot[k][JEND][i]   - pot[k][JEND+1][i]))/
                                          (dym[JEND]*dyp[JEND]*(dym[JEND] + dyp[JEND]));
        }
      }
    }

    if (grd->lbound[KDIR] != 0){
      for (j=JBEG; j<=JEND; j++){
        for (i=IBEG; i<=IEND; i++){
          d->acc_g[KDIR][KBEG-1][j][i] = -(POW2(dzp[KBEG] + dzm[KBEG])*(pot[KBEG][j][i]   - pot[KBEG-1][j][i]) -
                                           POW2(dzm[KBEG])            *(pot[KBEG+1][j][i] - pot[KBEG-1][j][i]))/
                                          (dzm[KBEG]*dzp[KBEG]*(dzm[KBEG] + dzp[KBEG]));
        }
      }
    }

    if (grd->rbound[KDIR] != 0){
      for (j=JBEG; j<=JEND; j++){
        for (i=IBEG; i<=IEND; i++){
          d->acc_g[KDIR][KEND+1][j][i] = -(POW2(dzp[KEND])            *(pot[KEND-1][j][i] - pot[KEND+1][j][i]) -
                                           POW2(dzm[KEND] + dzp[KEND])*(pot[KEND][j][i]   - pot[KEND+1][j][i]))/
                                          (dzm[KEND]*dzp[KEND]*(dzm[KEND] + dzp[KEND]));
        }
      }
    }
  }

}

#endif
