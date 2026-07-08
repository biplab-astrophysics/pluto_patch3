#include "pluto.h"

/* *************************************************************** */
void RestartGravityCart(Data *d, Grid *grid)
/*!
 ***************************************************************** */
{
  int i, j, k;

  MGLevel **levels = d->mg->mg_levels;
  MGGrid  **grids  = d->mg->mg_grids;

  int *ngh = grids[0]->ngh;

  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        levels[0]->sol[k-KBEG+ngh[KDIR]][j-JBEG+ngh[JDIR]][i-IBEG+ngh[IDIR]] = d->Gpot[k][j][i];
        levels[0]->source[k-KBEG+ngh[KDIR]][j-JBEG+ngh[JDIR]][i-IBEG+ngh[IDIR]] = d->Vc[RHO][k][j][i];
      }
    }
  }

  /* If isolated bc is used, calculate the boundary value from multipole expansion*/
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
  DefineBoundary(levels[0]->source,
                 grids[0],
                 levels[0]->boundary);
  #endif

  /* Fill the ghost cell values */
  BoundaryReconstruct(levels[0]->sol,
                      levels[0]->boundary,
                      grids[0]);

  /* x1-face */
  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      /* x1-beg*/
      for (i=0; i<ngh[IDIR]; i++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }

      /*x1-end*/
      for (i=IEND+1; i<NX1_TOT; i++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }
    }
  }

  /* x2-face */
  for (k=KBEG; k<=KEND; k++){
    for (i=IBEG; i<=IEND; i++){
      /* x2-beg */
      for (j=0; j<ngh[JDIR]; j++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }

      /* x2-end */
      for (j=JEND+1; j<NX2_TOT; j++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }
    }
  }

  /* x3-face */
  for (j=JBEG; j<=JEND; j++){
    for (i=IBEG; i<=IEND; i++){
      /* x3-beg */
      for (k=0; k<ngh[KDIR]; k++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }

      /*x3-end*/
      for (k=KEND+1; k<NX3_TOT; k++){
        d->Gpot[k][j][i] = levels[0]->sol[k][j][i];
      }
    }
  }
}