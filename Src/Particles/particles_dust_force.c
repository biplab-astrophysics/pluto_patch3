/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Compute dust-gas drag term.

  Compute the drag term from particles to grid and store it into 
  the d->Fdust array.
  Called at the fluid predictor step.

  \authors A. Mignone (mignone@to.infn.it)\n

  \b References
    - "Particle-gas Dynamics with Athena: Method and Convergence"\n
       Bai & Stone, ApJ (2010) 190, 297

  \date  Apr 14, 2019
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_Dust_ComputeForce (Data_Arr V, Data *d, Grid *grid)
/*!
 *
 *********************************************************************** */
{
#if PARTICLES_DUST_FEEDBACK == YES
  int    i, j, k, n, dir;
  int    i1,j1,k1;
  double vg[NVAR], fd[3];
  double ***Fd1 = d->Fdust[IDIR];
  double ***Fd2 = d->Fdust[JDIR];
  double ***Fd3 = d->Fdust[KDIR];
  double ***dV  = grid->dV;
  double R, tau_s;
  static double ***w;       /* Particle weights */
  static double ***lphi_g;  /* Gas (specific) angular momentum */
  particleNode *curNode;
  Particle *p;
  
/* --------------------------------------------------------
   0. Allocate memory, initialize arrays
   -------------------------------------------------------- */

  if (w == NULL) {
    w      = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
    lphi_g = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
  }  

  TOT_LOOP(k,j,i){

    Fd1[k][j][i] = 0.0;
    Fd2[k][j][i] = 0.0;
    Fd3[k][j][i] = 0.0;

    #if (GEOMETRY == POLAR) || (GEOMETRY == CYLINDRICAL)
    R = grid->x[IDIR][i];
    lphi_g[k][j][i] = d->Vc[iVPHI][k][j][i]*R;
    #elif GEOMETRY == SPHERICAL
    R = DIM_EXPAND(grid->x[IDIR][i], *grid->s[j], *1.0);
    lphi_g[k][j][i] = d->Vc[iVPHI][k][j][i]*R;
    #endif
  }

/* --------------------------------------------------------
   1. Loop over particles and start deposition process
   -------------------------------------------------------- */

  PARTICLES_LOOP(curNode, d->PHead){

    p = &(curNode->p);

  /* ------------------------------------------------------
     1a. Obtain particle weigths
     ------------------------------------------------------ */

    Particles_GetWeights(p, p->cell, w, grid);  
    i = p->cell[IDIR];
    j = p->cell[JDIR];
    k = p->cell[KDIR];

  /* ------------------------------------------------------
     1b. Compute gas velocity at particle position
     ------------------------------------------------------ */
  
    vg[RHO] = Particles_Interpolate(V[RHO], w, p->cell); 
    vg[VX1] = Particles_Interpolate(V[VX1], w, p->cell); 
    #if GEOMETRY == CARTESIAN
    vg[VX2] = Particles_Interpolate(V[VX2], w, p->cell); 
    vg[VX3] = Particles_Interpolate(V[VX3], w, p->cell);
    #elif GEOMETRY == CYLINDRICAL
    vg[VX2] = Particles_Interpolate(V[VX2], w, p->cell);
    vg[VX3] = Particles_Interpolate(lphi_g, w, p->cell);  /* Angular mom. */
    #elif GEOMETRY == POLAR
    vg[VX2] = Particles_Interpolate(lphi_g, w, p->cell);  /* Angular mom. */
    vg[VX3] = Particles_Interpolate(V[VX3], w, p->cell);
    #elif GEOMETRY == SPHERICAL
    vg[VX2] = Particles_Interpolate(V[VX2], w, p->cell);
    vg[VX3] = Particles_Interpolate(lphi_g, w, p->cell);  /* Angular mom. */
    #endif

  /* ------------------------------------------------------
     1c. Compute particle stopping time
     ------------------------------------------------------ */

    #if PARTICLES_DUST_STOPPING_TIME == USERDEF
    tau_s = Particles_Dust_StoppingTime (vg, p); /* Particle stopping time */
    #else
    tau_s = p->tau_s; /* Particle stopping time */
    #endif
    tau_s = MAX(tau_s, g_dt);   /* Eq. [8] in BS10 */

  /* ------------------------------------------------------
     1d. Compute drag force at particle position
     ------------------------------------------------------ */

    #if GEOMETRY == CARTESIAN
    fd[IDIR] = -p->mass*(p->speed[IDIR] - vg[VX1])/tau_s;
    fd[JDIR] = -p->mass*(p->speed[JDIR] - vg[VX2])/tau_s;
    fd[KDIR] = -p->mass*(p->speed[KDIR] - vg[VX3])/tau_s;
    #elif GEOMETRY == CYLINDRICAL
    R = p->coord[IDIR];

    fd[IDIR] = -p->mass*(p->speed[IDIR]   - vg[VX1])/tau_s;
    fd[JDIR] = -p->mass*(p->speed[JDIR]   - vg[VX2])/tau_s;
    fd[KDIR] = -p->mass*(p->speed[KDIR]*R - vg[VX3])/tau_s;  /* Angular mom. */
    #elif GEOMETRY == POLAR
    R = p->coord[IDIR];
    fd[IDIR] = -p->mass*(p->speed[IDIR]   - vg[VX1])/tau_s;
    fd[JDIR] = -p->mass*(p->speed[JDIR]*R - vg[VX2])/tau_s;  /* Angular mom. */
    fd[KDIR] = -p->mass*(p->speed[KDIR]   - vg[VX3])/tau_s;
    #elif GEOMETRY == SPHERICAL
    R = p->coord[IDIR]*sin(p->coord[JDIR]);
    fd[IDIR] = -p->mass*(p->speed[IDIR]   - vg[VX1])/tau_s;
    fd[JDIR] = -p->mass*(p->speed[JDIR]   - vg[VX2])/tau_s;
    fd[KDIR] = -p->mass*(p->speed[KDIR]*R - vg[VX3])/tau_s;  /* Angular mom. */
    #endif

  /* ------------------------------------------------------
     1e. Redistribute drag force to grid.
     ------------------------------------------------------ */

    for (n = 0; n < 3; n++){
      for (k1 = -INCLUDE_KDIR; k1 <= INCLUDE_KDIR; k1++){
      for (j1 = -INCLUDE_JDIR; j1 <= INCLUDE_JDIR; j1++){
      for (i1 = -INCLUDE_IDIR; i1 <= INCLUDE_IDIR; i1++){
        d->Fdust[n][k+k1][j+j1][i+i1] += fd[n]*w[k1][j1][i1];
      }}}      
    }
  }

/* --------------------------------------------------------
   2. Set boundary conditions to complete redistribution
      among processors
   -------------------------------------------------------- */

  Particles_DepositBoundaryExchange (d->Fdust, 3, grid);
  
/* --------------------------------------------------------
   3. Restore geometrical coefficients to obtain
      (linear) momentum drag force.
   -------------------------------------------------------- */

  TOT_LOOP(k,j,i){
    R = grid->x[IDIR][i];
    
    Fd1[k][j][i] /= dV[k][j][i];
    Fd2[k][j][i] /= dV[k][j][i];
    Fd3[k][j][i] /= dV[k][j][i];

    #if GEOMETRY == CYLINDRICAL
    Fd3[k][j][i] /= R;
    #elif GEOMETRY == POLAR
    R = grid->x[IDIR][i];
    Fd2[k][j][i] /= R;
    #elif GEOMETRY == SPHERICAL
    R = DIM_EXPAND(grid->x[IDIR][i], *grid->s[j], *1.0);
    Fd3[k][j][i] /= R;
    #endif    
  }
 
#endif /* PARTICLES_DUST_FEEDBACK == YES */ 
}
