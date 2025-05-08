/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Miscellaneous function to compute feedback from dust to fluid.

  \authors A. Mignone (mignone@to.infn.it)\n

  \b References
    - "Particle-gas Dynamics with Athena: Method and Convergence"\n
       Bai & Stone, ApJ (2010) 190, 297

  \date   Feb 21, 2019
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_Dust_StatesSource(Sweep *sweep, Data_Arr Fdust,
                                 double dt,  int beg, int end, Grid *grid)
/*!
 *  Add drag source term to L/R sweeps during the predictor step of
 *  CTU algorithm.
 *
 *********************************************************************** */
{
#if PARTICLES_DUST_FEEDBACK == YES
  int    i,j,k;

  const State *stateC = &(sweep->stateC);
  const State *stateL = &(sweep->stateL);
  const State *stateR = &(sweep->stateR);

  double **v  = stateC->v;
  double **vp = stateL->v;
  double **vm = stateR->v-1;

  double ***Fx1 = Fdust[IDIR];
  double ***Fx2 = Fdust[JDIR];
  double ***Fx3 = Fdust[KDIR];

  double eps;

  if (g_dir == IDIR) {
    j = g_j;
    k = g_k;
    for (i = beg; i <= end; i++){
      eps         = dt/v[i][RHO];
      vp[i][VX1] -= eps*Fx1[k][j][i];  
      vm[i][VX1] -= eps*Fx1[k][j][i];  

      vp[i][VX2] -= eps*Fx2[k][j][i];  
      vm[i][VX2] -= eps*Fx2[k][j][i];  

      vp[i][VX3] -= eps*Fx3[k][j][i];  
      vm[i][VX3] -= eps*Fx3[k][j][i];
    }  
  }

  if (g_dir == JDIR) {
    i = g_i;
    k = g_k;
    for (j = beg; j <= end; j++){
      eps         = dt/v[j][RHO];
      vp[j][VX1] -= eps*Fx1[k][j][i];  
      vm[j][VX1] -= eps*Fx1[k][j][i];  
      
      vp[j][VX2] -= eps*Fx2[k][j][i];  
      vm[j][VX2] -= eps*Fx2[k][j][i];   
      
      vp[j][VX3] -= eps*Fx3[k][j][i];  
      vm[j][VX3] -= eps*Fx3[k][j][i];
    }  
  }

  if (g_dir == KDIR) {  
    i = g_i;
    j = g_j;
    for (k = beg; k <= end; k++){
      eps         = dt/v[k][RHO];
      vp[k][VX1] -= eps*Fx1[k][j][i];  
      vm[k][VX1] -= eps*Fx1[k][j][i];  
      
      vp[k][VX2] -= eps*Fx2[k][j][i];  
      vm[k][VX2] -= eps*Fx2[k][j][i];   
      
      vp[k][VX3] -= eps*Fx3[k][j][i];  
      vm[k][VX3] -= eps*Fx3[k][j][i];
    }  
  }
#endif  /* PARTICLES_DUST_FEEDBACK == YES */
}

/* ********************************************************************* */
void Particles_Dust_ConservativeFeedback(Data_Arr U, Data_Arr Fdust,
                                         double dt, RBox *box)
/*!
 *  Conservative feedback:
 *
 *   (\rho v)_g -= dt*rho(dust)*F
 *
 *  Here F is the acceleration drag.
 *********************************************************************** */
{
#if PARTICLES_DUST_FEEDBACK == YES
  int    i,j,k;
  double h;

  #if EOS != ISOTHERMAL
   #error "! Dust module supports only ISOTHERMAL EoS"
  #endif 

  h   = dt;
  BOX_LOOP(box,k,j,i){
    U[k][j][i][MX1] -= h*Fdust[IDIR][k][j][i];  
    U[k][j][i][MX2] -= h*Fdust[JDIR][k][j][i];
    U[k][j][i][MX3] -= h*Fdust[KDIR][k][j][i];
  }
#endif  /* PARTICLES_DUST_FEEDBACK == YES */
}
