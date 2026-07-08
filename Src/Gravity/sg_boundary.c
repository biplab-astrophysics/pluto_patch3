#include "pluto.h"

/* *************************************************************** */
void UpdateBoundary(double ***u, double ***Y, MGGrid *grd)
/*!
 ***************************************************************** */
{
  int i, j, k;

  int gp = grd->gp;

  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  for (j=jbeg; j<=jend; j++){
    for (i=ibeg; i<=iend; i++){
      for (k=0; k<gp; k++){
        Y[k][j][i] = u[k][j][i];
      }
      for (k=kend+1; k<=kend+gp; k++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }

  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=0; i<gp; i++){
        Y[k][j][i] = u[k][j][i];
      }
      for (i=iend+1; i<=iend+gp; i++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }

  for (k=kbeg; k<=kend; k++){
    for (i=ibeg; i<=iend; i++){
      for (j=0; j<gp; j++){
        Y[k][j][i] = u[k][j][i];
      }
      for (j=jend+1; j<=jend+gp; j++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }
}

/* *************************************************************** */
void FillGhostSingleGrid(double ***u, MGGrid *grd)
/*!
 ***************************************************************** */
{
  int i,j,k,m;
  int gp = grd->gp;

  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  int *lbound = grd->lbound;
  int *rbound = grd->rbound;

  /* x1-beg boundary */
  if (lbound[IDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (m=2; m<=gp; m++){
          u[k][j][ibeg-m] = 2.*u[k][j][ibeg-(m-1)] - u[k][j][ibeg-(m-2)];
        }
      }
    }
  }

  /* x1-end boundary */
  if (rbound[IDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (m=2; m<=gp; m++){
          u[k][j][iend+m] = 2.*u[k][j][iend+(m-1)] - u[k][j][iend +(m-2)];
        }
      }
    }
  }

  /* x2-beg boundary */
  if (lbound[JDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[k][jbeg-m][i] = 2.*u[k][jbeg-(m-1)][i] - u[k][jbeg-(m-2)][i];
        }
      }
    }
  }

  /* x2-end boundary */
  if (rbound[JDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[k][jend+m][i] = 2.*u[k][jend+(m-1)][i] - u[k][jend+(m-2)][i];
        }
      }
    }
  }

  /* x3-beg boundary */
  if (lbound[KDIR] !=0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[kbeg-m][j][i] = 2.*u[kbeg-(m-1)][j][i] - u[kbeg-(m-2)][j][i];
        }
      }
    }
  }

  /* x3-end boundary. */
  if (rbound[KDIR] !=0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[kend+m][j][i] = 2.*u[kend+(m-1)][j][i] - u[kend+(m-2)][j][i];
        }
      }
    }
  }
}
