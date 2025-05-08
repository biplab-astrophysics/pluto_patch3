/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Push lagrangian particles
 
 Updata particle position by interpolating the gas velocity.

 \authors  A. Mignone (mignone@to.infn.it)\n
           B. Vaidya (bvaidya@unito.it)\n
 
 \date    Aug 23, 2019
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

#define PARTICLES_LP_NCELL_MAX 1.8

/* ********************************************************************* */
void Particles_LP_Update (Data *d, timeStep *Dts, double dt, Grid *grid)
/*!
 *
 * \param [in]   d      Pointer to PLUTO data structure.
 * \param [in]   dt     Time step dt.
 * \param [in]   grid   Pointer to the PLUTO grid structure.
 *********************************************************************** */
{  
  int dir;
  double *xp0, *xp, vp[3];
  double inv_dt, scrh;
  static double ***w;
  particleNode *curNode;
  particleProbe probe;
  Particle *p;

#if SHOW_TIMING
  clock_t clock_beg = clock();
#endif

  if (w == NULL) w = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);

/* ----------------------------------------------
   1. First integration stage
      [Also: Fix values and reset coord_old]
   ---------------------------------------------- */

  inv_dt  = 1.e-18;
  if (g_intStage == 1){
    PARTICLES_LOOP(curNode, d->PHead){
      p   = &(curNode->p);
      xp0 = p->coord_old;
      xp  = p->coord;
      for (dir = 0; dir < 3; dir++) p->coord_old[dir] = p->coord[dir];
      
    /* -- 1a. Interpolate fluid velocity at particle position -- */
      
      #if PARTICLES_LP_SPECTRA == YES

    /* -- Interpolate various quantities (including velocity)
          at the particle position -- */

      Particles_LP_FixValue(p, &probe, d, grid); 
      #else
      Particles_GetWeights(p, p->cell, w, grid);  
      p->speed[IDIR] = Particles_Interpolate(d->Vc[VX1], w, p->cell);
      p->speed[JDIR] = Particles_Interpolate(d->Vc[VX2], w, p->cell);
      p->speed[KDIR] = Particles_Interpolate(d->Vc[VX3], w, p->cell);
      #endif
      for (dir = 0; dir < 3; dir++) vp[dir] = p->speed[dir];

    /* -- 1b. Geometrical factors -- */

      #if GEOMETRY == CYLINDRICAL
      vp[KDIR] /= xp[IDIR];
      #elif GEOMETRY == POLAR
      vp[JDIR] /= xp[IDIR];
      #elif GEOMETRY == SPHERICAL
      vp[JDIR] /= xp[IDIR];
      double th = xp[JDIR];
      vp[KDIR] /= xp[IDIR]*sin(th);
      #endif

    /* -- 1c. Push particles -- */

      for (dir = 0; dir < 3; dir++) xp[dir] += dt*vp[dir];
    } 
  }
 
//Particles_Boundary(d, grid);
//Particles_BoundaryExchange(d, grid);

/* ----------------------------------------------
   2. Second integration stage
   ---------------------------------------------- */

  if (g_intStage == 2){
    PARTICLES_LOOP(curNode, d->PHead){
      p = &(curNode->p);
      xp0 = p->coord_old;
      xp  = p->coord;

    /* -- 2a. Interpolate fluid velocity at particle position -- */

      Particles_GetWeights(p, p->cell, w, grid);
      p->speed[IDIR] = vp[IDIR] = Particles_Interpolate(d->Vc[VX1], w, p->cell);
      p->speed[JDIR] = vp[JDIR] = Particles_Interpolate(d->Vc[VX2], w, p->cell);
      p->speed[KDIR] = vp[KDIR] = Particles_Interpolate(d->Vc[VX3], w, p->cell);

    /* -- 2b. Geometrical factors -- */

      #if GEOMETRY == CYLINDRICAL
      vp[KDIR] /= xp[IDIR];
      #elif GEOMETRY == POLAR
      vp[JDIR] /= xp[IDIR];
      #elif GEOMETRY == SPHERICAL
      vp[JDIR] /= xp[IDIR];
      double th = xp[JDIR];
      vp[KDIR] /= xp[IDIR]*sin(th);
      #endif

    /* -- 2c. Push particles -- */

      for (dir = 0; dir < 3; dir++){
        #if TIME_STEPPING == RK2                
        xp[dir] = 0.5*(xp0[dir]+ xp[dir] + dt*vp[dir]);
        #elif TIME_STEPPING == RK3
        xp[dir] = 0.25*(3.0*xp0[dir]+ xp[dir] + dt*vp[dir]);
        #else
        xp[dir] = xp0[dir] + dt*vp[dir];
        #endif
      }

    /* -- 2d. Obtain time step -- */

      #if TIME_STEPPING != RK3
      for (dir = 0; dir < DIMENSIONS; dir++) {
        scrh   = 0.5*( fabs(p->speed[dir]) + fabs(p->speed_old[dir]) );
        scrh  /= PARTICLES_LP_NCELL_MAX*grid->dx[dir][p->cell[dir]];
        inv_dt = MAX(inv_dt,scrh); 
      }
      #endif

    }
  }

//Particles_Boundary(d, grid);
//Particles_BoundaryExchange(d, grid);

/* ----------------------------------------------
   3. Third integration stage 
   ---------------------------------------------- */

  #if TIME_STEPPING == RK3
  if (g_intStage == 3){
    PARTICLES_LOOP(curNode, d->PHead){
      p = &(curNode->p);
      xp0 = p->coord_old;
      xp  = p->coord;

    /* -- 3a. Interpolate fluid velocity at particle position -- */

      Particles_GetWeights(p, p->cell, w, grid);
      p->speed[IDIR] = vp[IDIR] = Particles_Interpolate(d->Vc[VX1], w, p->cell);
      p->speed[JDIR] = vp[JDIR] = Particles_Interpolate(d->Vc[VX2], w, p->cell);
      p->speed[KDIR] = vp[KDIR] = Particles_Interpolate(d->Vc[VX3], w, p->cell);

    /* -- 3b. Geometrical factors -- */

      #if GEOMETRY == CYLINDRICAL
      vp[KDIR] /= xp[IDIR];
      #elif GEOMETRY == POLAR
      vp[JDIR] /= xp[IDIR];
      #elif GEOMETRY == SPHERICAL
      vp[JDIR] /= xp[IDIR];
      double th = xp[JDIR];
      vp[KDIR] /= xp[IDIR]*sin(th);
      #endif

    /* -- 3c. Push particles -- */

      for (dir = 0; dir < 3; dir++){
        xp[dir] = (xp0[dir]+ 2.0*(xp[dir] + dt*vp[dir]))/3.0;
      }

    /* -- 3d. Obtain time step -- */

      #if TIME_STEPPING == RK3
      for (dir = 0; dir < DIMENSIONS; dir++) {
        scrh   = 0.5*( fabs(p->speed[dir]) + fabs(p->speed_old[dir]) );
        scrh  /= PARTICLES_LP_NCELL_MAX*grid->dx[dir][p->cell[dir]];
        inv_dt = MAX(inv_dt,scrh); 
      }
      #endif

    } 
  }
  #endif

  Dts->invDt_particles = inv_dt;

/* ----------------------------------------------
   4. Set boundary conditions
   ---------------------------------------------- */

  if (   (TIME_STEPPING == RK3 && g_intStage == 3)
      || (TIME_STEPPING != RK3 && g_intStage == 2) ) {
    Particles_Boundary(d, grid);
    Particles_BoundaryExchange(d, grid);
  }

#if SHOW_TIMING
  Dts->clock_particles = (double)(clock() - clock_beg)/CLOCKS_PER_SEC;
#endif

}

