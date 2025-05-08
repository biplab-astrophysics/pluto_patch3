/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Update Dust particles.

  In polar coordinates, particle coordinate and position corresponds to
  - <tt> p->coord = (R,  phi,  z) </tt> 
  - <tt> p->speed = (vR, vphi, vz) </tt>

  In spherical,
  - <tt> p->coord = (r,  theta,  phi) </tt> 
  - <tt> p->speed = (vr, vtheta, vphi) </tt>


  \authors A. Mignone (mignone@ph.unito.it)\n

  \b References
    - "Particle-gas Dynamics with Athena: Method and Convergence"\n
       Bai & Stone, ApJ (2010) 190, 297

  \date  Feb 17, 2019
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

#if GEOMETRY != CARTESIAN

/* ********************************************************************* */
void Particles_Dust_Update(Data *d, timeStep *Dts, double dt, Grid *grid)
/*!
 * Position Verlet Algorithm for updating dust particles
 *
 * With FARGO, we solve
 *
 * dx/dt  = v'
 * dv'/dt = a'
 *
 * A separate advection step is carried out to account for orbital
 * advection (y -> y - q*Omega*dt)
 *
 *********************************************************************** */
{
  int    i,j,k, dir;
  int    i1,j1,k1,n;
  int    ncycle, nsub; 
  int    Nmax = 1, nelem = 3;
  double vg[256], a[3], scrh;
  double dt0, inv_dt, tau_s;
  double qd[3], Fc[3], vp[3], g[3];
  double speed_old[3], coord_old[3];

  #if (GEOMETRY == POLAR) || (GEOMETRY == CYLINDRICAL)
  double R,  phi,  z;
  double vR, lphi, vz;
  double lphi0, lphi_h;
  #else
  #error Cannot use RK2 in this geometry 
  #endif
  static double ***w, a1[3];
  static Data_Arr dM, dM_tot, Fdust0;

  particleNode *CurNode;
  Particle *p;
  
#if SHOW_TIMING
  clock_t clock_beg = clock(), clock0;
#endif

Boundary (d, ALL_DIR, grid);

/* --------------------------------------------------------
   0. Allocate memory
   -------------------------------------------------------- */
  
  if (w == NULL){
    w      = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
    dM_tot = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
    dM     = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
    Fdust0 = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
  }

#if PARTICLES_DUST_FEEDBACK == YES  
  for (dir = 0; dir < nelem; dir++) {
    TOT_LOOP(k,j,i) {
      dM_tot[dir][k][j][i] = 0.0;
      #if TIME_STEPPING == RK2                       /* Save Fdust at t^n for */
      Fdust0[dir][k][j][i] = d->Fdust[dir][k][j][i]; /* time-interpolation */
      #endif
    }  
  }
#endif

/* -- Equilibrium background flow -- */
#if GEOMETRY != CARTESIAN
static double ***vphi_sR;
if (vphi_sR == NULL) vphi_sR = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
TOT_LOOP(k,j,i){
  double vgas[256];
  double x1 = grid->xgc[IDIR][i];
  double x2 = grid->xgc[JDIR][j];
  double x3 = grid->xgc[KDIR][k];
  
  Init (vgas,x1, x2,x3);
  vphi_sR[k][j][i] = d->Vc[iVPHI][k][j][i]/vgas[iVPHI];
}
#endif

/* ---------------------------------------------------------
   1. Initialize sub-cycling
   --------------------------------------------------------- */

  dt0    = dt;      /* Save initial time step */

  inv_dt = 1.e-18;
  nsub   = ceil(dt*Dts->invDt_particles);
  Dts->Nsub_particles = 1; /* = nsub; */
  dt     = dt/(double)nsub;

/* --------------------------------------------------------
   2. Start sub-cycling 
   -------------------------------------------------------- */

  for (ncycle = 0; ncycle < nsub; ncycle++){

    for (dir = 0; dir < nelem; dir++) TOT_LOOP(k,j,i) dM[dir][k][j][i] = 0.0;

  /* ------------------------------------------------------
     2b. Update particles
     ------------------------------------------------------ */
  
    PARTICLES_LOOP(CurNode, d->PHead){
      p = &(CurNode->p);

      // Stokes= tau_s * Omega    we save the Stokes number in p-> tau_s
      R    = p->coord[IDIR];
      
    /* ------------------------------------------
       2A. Save initial coordinates
       ------------------------------------------ */

      for(dir = 0; dir < 3; dir++){
        speed_old[dir] = p->speed[dir];  
        coord_old[dir] = p->coord[dir];  
      }

    /* ------------------------------------------
       Compute weights
       ------------------------------------------ */

      #if GEOMETRY == CYLINDRICAL
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      z   = p->coord[JDIR]; vz   = p->speed[JDIR];
      phi = p->coord[KDIR]; lphi = p->speed[KDIR]*R; 
      #elif GEOMETRY == POLAR
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      phi = p->coord[JDIR]; lphi = p->speed[JDIR]*R; 
      z   = p->coord[KDIR]; vz   = p->speed[KDIR];
      #endif
      
      lphi0 = lphi;

      #if GEOMETRY == CYLINDRICAL
      BodyForceVector(NULL, g, R, z, phi);
      #elif GEOMETRY == POLAR
      BodyForceVector(NULL, g, R, phi, z);
      #endif
      Particles_GetWeights(p, p->cell, w, grid);  
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

      #if PARTICLES_SHAPE >= 0
      vg[RHO] = Particles_Interpolate(d->Vc[RHO], w, p->cell); 
      #if GEOMETRY == CYLINDRICAL
      vg[VX1] = Particles_Interpolate(d->Vc[VX1], w, p->cell); 
      vg[VX2] = Particles_Interpolate(d->Vc[VX2], w, p->cell);
      vg[VX3] = Particles_Interpolate(lphi_g, w, p->cell); 
      #elif GEOMETRY == POLAR
      vg[VX1] = Particles_Interpolate(d->Vc[VX1], w, p->cell); 
      vg[VX2] = Particles_Interpolate(lphi_g, w, p->cell); 
      vg[VX3] = Particles_Interpolate(d->Vc[VX3], w, p->cell);
      #endif
      #elif PARTICLES_SHAPE == -1
      Init (vg, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      vg[iVPHI] *= p->coord[IDIR];
      #endif  /* PARTICLES_SHAPE >= 0 */

   /* -------------------------------------------
      Compute particle stopping time
      ------------------------------------------- */

      #if PARTICLES_DUST_STOPPING_TIME == USERDEF
      tau_s = Particles_Dust_StoppingTime (vg,p); /* Particle stopping time */
      #else
      tau_s = p->tau_s; /* Particle stopping time */
      #endif

   /* -------------------------------------------
       [2.1] PREDICTOR Step:

         x(n+1/2) = x(n) + 0.5*dt*v(n)
         v(n+1/2) = v(n) + 0.5*dt*a(n)
      ------------------------------------------- */

      #if GEOMETRY == CYLINDRICAL
      p->coord[IDIR] += 0.5*dt*vR; 
      p->coord[JDIR] += 0.5*dt*vz;
      p->coord[KDIR] += 0.5*dt*lphi/(R*R);

      p->speed[IDIR] += 0.5*dt*(g[IDIR]   + lphi*lphi/(R*R*R) - (vR - vg[VX1])/tau_s);
      p->speed[JDIR] += 0.5*dt*(g[JDIR]   - (vz - vg[VX2])/tau_s);
      lphi           += 0.5*dt*(g[KDIR]*R - (lphi - vg[VX3])/tau_s);
      #elif GEOMETRY == POLAR
      p->coord[IDIR] += 0.5*dt*vR; 
      p->coord[JDIR] += 0.5*dt*lphi/(R*R);
      p->coord[KDIR] += 0.5*dt*vz;

      p->speed[IDIR] += 0.5*dt*(g[IDIR]   + lphi*lphi/(R*R*R) - (vR - vg[VX1])/tau_s);
      lphi           += 0.5*dt*(g[JDIR]*R - (lphi - vg[VX2])/tau_s);
      p->speed[KDIR] += 0.5*dt*(g[KDIR]   - (vz - vg[VX3])/tau_s);
      #endif

    /* ------------------------------------------
       [2.2] CORRECTOR Step:

         x(n+1) = x(n) + dt*v(n+1/2)
         v(n+1) = v(n) + dt*a(n+1/2)
       ------------------------------------------ */


      #if GEOMETRY == CYLINDRICAL
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      z   = p->coord[JDIR]; vz   = p->speed[JDIR];
      phi = p->coord[KDIR]; 
      BodyForceVector(NULL, g, R, z, phi);
      #elif GEOMETRY == CYLINDRICAL
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      phi = p->coord[JDIR]; 
      z   = p->coord[KDIR]; vz   = p->speed[KDIR];
      BodyForceVector(NULL, g, R, phi, z);
      #endif
      Particles_GetWeights(p, p->cell, w, grid);  
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

      #if PARTICLES_SHAPE >= 0
      vg[RHO] = Particles_Interpolate(d->Vc[RHO], w, p->cell); 
      #if GEOMETRY == CYLINDRICAL
      vg[VX1] = Particles_Interpolate(d->Vc[VX1], w, p->cell); 
      vg[VX2] = Particles_Interpolate(d->Vc[VX2], w, p->cell);
      vg[VX3] = Particles_Interpolate(lphi_g, w, p->cell); 
      #elif GEOMTRY == POLAR
      vg[VX1] = Particles_Interpolate(d->Vc[VX1], w, p->cell); 
      vg[VX2] = Particles_Interpolate(lphi_g, w, p->cell); 
      vg[VX3] = Particles_Interpolate(d->Vc[VX3], w, p->cell);
      #endif
      #elif PARTICLES_SHAPE == -1
      Init (vg, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      vg[iVPHI] *= p->coord[IDIR];
      #endif  /* PARTICLES_SHAPE >= 0 */

   /* -------------------------------------------
      Compute particle stopping time
      ------------------------------------------- */

      #if PARTICLES_DUST_STOPPING_TIME == USERDEF
      tau_s = Particles_Dust_StoppingTime (vg,p); /* Particle stopping time */
      #else
      tau_s = p->tau_s; /* Particle stopping time */
      #endif

      #if GEOMETRY == CYLINDRICAL
      p->coord[IDIR] = coord_old[IDIR] + dt*vR; 
      p->coord[JDIR] = coord_old[JDIR] + dt*vz;
      p->coord[KDIR] = coord_old[KDIR] + dt*lphi/(R*R);

      p->speed[IDIR] = speed_old[IDIR] + dt*(g[IDIR] + lphi*lphi/(R*R*R)
                                                     - (vR - vg[VX1])/tau_s);
      p->speed[JDIR] = speed_old[JDIR] + dt*(g[JDIR] - (vz - vg[VX2])/tau_s);
      lphi           = lphi0           + dt*(g[KDIR]*R - (lphi - vg[VX3])/tau_s);

      p->speed[KDIR] = lphi/p->coord[IDIR];
      
      #elif GEOMETRY == POLAR
      p->coord[IDIR] = coord_old[IDIR] + dt*vR; 
      p->coord[JDIR] = coord_old[JDIR] + dt*lphi/(R*R);
      p->coord[KDIR] = coord_old[KDIR] + dt*vz;

      p->speed[IDIR] = speed_old[IDIR] + dt*(g[IDIR] + lphi*lphi/(R*R*R)
                                                     - (vR - vg[VX1])/tau_s);
      lphi           = lphi0           + dt*(g[JDIR]*R - (lphi - vg[VX2])/tau_s);
      p->speed[KDIR] = speed_old[KDIR] + dt*(g[KDIR] - (vz - vg[VX3])/tau_s);

      p->speed[JDIR] = lphi/p->coord[IDIR];
      #endif

    /* ------------------------------------------
       2F. Deposit momentum change
      ------------------------------------------- */

      #if PARTICLES_DUST_FEEDBACK == YES
      vp[IDIR] = 0.5*(p->speed[IDIR] + speed_old[IDIR]);
      vp[JDIR] = 0.5*(p->speed[JDIR] + speed_old[JDIR]);
      vp[KDIR] = 0.5*(p->speed[KDIR] + speed_old[KDIR]);
 
      qd[IDIR] = p->rho*(p->speed[IDIR] - speed_old[IDIR]);
      qd[JDIR] = p->rho*(p->speed[JDIR] - speed_old[JDIR]);
      qd[KDIR] = p->rho*(p->speed[KDIR] - speed_old[KDIR]);
            
      for (n = 0; n < nelem; n++){
        for (k1 = -INCLUDE_KDIR; k1 <= INCLUDE_KDIR; k1++){
        for (j1 = -INCLUDE_JDIR; j1 <= INCLUDE_JDIR; j1++){
        for (i1 = -INCLUDE_IDIR; i1 <= INCLUDE_IDIR; i1++){
          dM[n][k+k1][j+j1][i+i1] += qd[n]*w[k1][j1][i1];
        }}}
      }
      #endif

    /* -- 2G. Compute time step restriction -- */
  
      for (dir = 0; dir < DIMENSIONS; dir++) {
        scrh   = 0.5*(fabs(p->speed[dir]) + fabs(speed_old[dir]));
        scrh  /= 0.9*Nmax*grid->dx[dir][p->cell[dir]];
        inv_dt = MAX(inv_dt,scrh);
      }
      
    }  /* End loop on particles */

  /* ----------------------------------------------------
     3. Synchronize deposit array and sum
     ---------------------------------------------------- */

    #if PARTICLES_DUST_FEEDBACK == YES
    Particles_DepositBoundaryExchange (dM, 3, grid);
    for (dir = 0; dir < 3; dir++) {
      TOT_LOOP(k,j,i) dM_tot[dir][k][j][i] += dM[dir][k][j][i];
    }
    for (dir = 0; dir < 3; dir++) {
      TOT_LOOP(k,j,i) {
        #ifdef CTU
        d->Fdust[dir][k][j][i] = dM_tot[dir][k][j][i]/dt0;
        #elif TIME_STEPPING == RK2
        d->Fdust[dir][k][j][i] = 2.0*dM_tot[dir][k][j][i]/dt0 - Fdust0[dir][k][j][i];
        #endif
      }
    }
    #endif

  /* ----------------------------------------------------
     4. Set boundary conditions
     ---------------------------------------------------- */

    Particles_Boundary(d, grid);
    Particles_BoundaryExchange(d, grid);

#if SHOW_TIMING
    clock0 = clock();
#endif

  }  /* End loop on sub-cycles */

  Dts->invDt_particles = inv_dt;  

//print ("<<[Dust_Update]\n");

#if SHOW_TIMING
{
  double dclock_tot;

  Dts->clock_particles = (double)(clock() - clock_beg)/CLOCKS_PER_SEC;
  dclock_tot = (double)(clock() - clock_beg)/CLOCKS_PER_SEC;
  
  printLog ("  Total: %f, [%8.3e per particle]\n",dclock_tot,
                                               dclock_tot/p_nparticles);
  
}
#endif
}

#endif  /* GEOMETRY != CARTESIAN */

