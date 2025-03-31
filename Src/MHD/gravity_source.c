#include "pluto.h"

#if (SELF_GRAV || ((PARTICLES == PARTICLES_SINK) && \
    (ACTIVE_SINK && SINK_TO_GAS_FORCE)))

/* ********************************************************************* */
void AddGravitySourceTerm (const Sweep *sweep, timeStep *Dts,
                          int beg, int end, double dt, Grid *grid)
/*!
 *
 *
 *
 *
 ********************************************************************** */
{
  int    i, j, k, nv;

  const State *stateC = &(sweep->stateC);
  const State *stateL = &(sweep->stateL);
  const State *stateR = &(sweep->stateR);


  double ***dV = grid->dV;
  double **rhs  = sweep->rhs;
  double **flux = sweep->flux;
  double vc[NVAR], *vg;
  
  double **g_c  = sweep->g_c;

  i = g_i;
  j = g_j;
  k = g_k;

  if (g_dir == IDIR){
    for (i=beg; i<=end; i++){
      vg = stateC->v[i];
      rhs[i][MX1] += dt*vg[RHO]*g_c[i][IDIR]*REDUCED_G;
      IF_DUST_FLUID( rhs[i][MX1_D] += dt*vg[RHO_D]*g_c[i][IDIR]*REDUCED_G;)
      IF_ENERGY(rhs[i][ENG] += dt*0.5*(flux[i][RHO] + flux[i-1][RHO])*g_c[i][IDIR]*REDUCED_G;)
    }
  }else if (g_dir == JDIR){
    for (j=beg; j<=end; j++){
      vg = stateC->v[j];
      rhs[j][MX2]   += dt*vg[RHO]*g_c[j][JDIR]*REDUCED_G;
      IF_DUST_FLUID(rhs[j][MX2_D] += dt*vg[RHO_D]*g_c[j][JDIR]*REDUCED_G;)
      IF_ENERGY(rhs[j][ENG] += dt*0.5*(flux[j][RHO] + flux[j-1][RHO])*g_c[j][JDIR]*REDUCED_G;)
    }
  }else if (g_dir == KDIR){
    for (k=beg; k<=end; k++){
      vg = stateC->v[k];
      rhs[k][MX3]   += dt*vg[RHO]*g_c[k][KDIR]*REDUCED_G;
      IF_DUST_FLUID(rhs[k][MX3_D] += dt*vg[RHO_D]*g_c[k][KDIR]*REDUCED_G;)
      IF_ENERGY(rhs[k][ENG] += dt*0.5*(flux[k][RHO] + flux[k-1][RHO])*g_c[k][KDIR]*REDUCED_G;) 
    }
  }

}
#endif
