/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Dust particle mover in Cartesian coordinates

  \authors A. Mignone (mignone@to.infn.it)\n

  \b References
    - "Particle-gas Dynamics with Athena: Method and Convergence"\n
       Bai & Stone, ApJ (2010) 190, 297

  \date  July 15, 2020
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

#if GEOMETRY == CARTESIAN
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
  double qd[3], Fc[3], vmid[3], xmid[3];
  double speed_old[3], coord_old[3];
  #ifdef SB_OMEGA
  double qOm = SB_Q*SB_OMEGA;
  #endif
  double g[3] = {0.0, 0.0, 0.0};
  
  static double ***w, **L, **Linv, a1[3];
  static double **Linv2;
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
    L      = ARRAY_2D(3,3,double);
    Linv   = ARRAY_2D(3,3,double);
Linv2   = ARRAY_2D(3,3,double);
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

/* --------------------------------------------------------  
   1. Initialize sub-cycling
   -------------------------------------------------------- */

  dt0    = dt;      /* Save initial time step */
  inv_dt = 1.e-18;
/*  nsub   = ceil(dt*Dts->invDt_particles);  Disabled */
  Dts->Nsub_particles = nsub = 1; /* =  nsub */
  dt     = dt/(double)nsub;
  
/* --------------------------------------------------------
   2. Start sub-cycling 
   -------------------------------------------------------- */

  Dts->invDt_particles = 1.e-38;
  for (ncycle = 0; ncycle < nsub; ncycle++){

    for (dir = 0; dir < nelem; dir++) TOT_LOOP(k,j,i) dM[dir][k][j][i] = 0.0;

  /* --------------------------------------------
     2a. Update particles
     -------------------------------------------- */
  
    PARTICLES_LOOP(CurNode, d->PHead){
      p     = &(CurNode->p);

    /* ----------------------------------------------------
       2A. Drift by dt/2: x^n -> x^{n+1/2}, and
           interpolate gas velocity at this new position
       ---------------------------------------------------- */    

      for(dir = 0; dir < 3; dir++){
        speed_old[dir] = p->speed[dir];  
        coord_old[dir] = p->coord[dir];  
        p->coord[dir] += 0.5*dt*p->speed[dir]; /* This is x(n+1/2) */
      }

    /* -- Compute weights and indices at x^{n+1/2} -- */
  
      Particles_GetWeights(p, p->cell, w, grid);  
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

    /* -- Compute gas velocity at particle position -- */

      #if PARTICLES_SHAPE >= 0
      vg[VX1] = Particles_Interpolate(d->Vc[VX1], w, p->cell); 
      vg[VX2] = Particles_Interpolate(d->Vc[VX2], w, p->cell); 
      vg[VX3] = Particles_Interpolate(d->Vc[VX3], w, p->cell);
      #elif PARTICLES_SHAPE == -1
      Init (vg, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif

    /* ----------------------------------------------------
       2B. Compute particle stopping time.
       ---------------------------------------------------- */

      #if PARTICLES_DUST_STOPPING_TIME == USERDEF
      vg[RHO] = Particles_Interpolate(d->Vc[RHO], w, p->cell); 
      tau_s = Particles_Dust_StoppingTime (vg, p); /* Particle stopping time */
      #else
      tau_s = p->tau_s; /* Particle stopping time */
      #endif

    /* ----------------------------------------------------
       2C. Kick by a full step 
       ---------------------------------------------------- */    

#if PARTICLES_DUST_TIME_STEPPING == SEMI_IMPLICIT
      #ifdef SHEARINGBOX
    /* ----------------------------------------------------
       2C-[SemiImpl, SB]. Shearingbox, semi-implicit method.
       ---------------------------------------------------- */    

    /* -- Compute the L matrix and its inverse -- */
    /* [This could be moved before the PARTICLES_LOOP
        only if tau_s is constant and the same for all particles ] */

      i = IDIR; j = JDIR; k = KDIR;
      scrh = SB_OMEGA*dt;
      #ifdef FARGO
      L[i][i] = 1.0 + 0.5*dt/tau_s;  L[i][j] = -scrh;   L[i][k] = 0.0;
      L[j][i] = (1.0-0.5*SB_Q)*scrh; L[j][j] = L[i][i]; L[j][k] = 0.0;
      L[k][i] = 0.0;                 L[k][j] = 0.0;     L[k][k] = L[i][i];
      
      double dt0 = SB_OMEGA*dt;
      double b1  = 1.0 + dt/(2.0*tau_s);
      double den = dt0*dt0*(1.0 - SB_Q*0.5) + b1*b1;
      Linv[i][i] = b1/den;      Linv[i][j] = dt0/den;    Linv[i][k] = 0.0;
      Linv[j][i] = -Linv[i][j]; Linv[j][j] = Linv[i][i]; Linv[j][k] = 0.0;
      Linv[k][i] =         0.0; Linv[k][j] =     0.0;    Linv[k][k] = 1.0/b1;
      Linv[j][i] *= 1.0 - 0.5*SB_Q; 
      #else
      L[i][i] = 1.0 + 0.5*dt/tau_s; L[i][j] = -scrh;   L[i][k] = 0.0;
      L[j][i] = scrh;               L[j][j] = L[i][i]; L[j][k] = 0.0;
      L[k][i] = 0.0;                L[k][j] = 0.0;     L[k][k] = L[i][i];
      
      double dt0 = SB_OMEGA*dt;
      double b1  = 1.0 + dt/(2.0*tau_s);
      double den = dt0*dt0 + b1*b1;
      Linv[i][i] = b1/den;      Linv[i][j] = dt0/den;    Linv[i][k] = 0.0;
      Linv[j][i] = -Linv[i][j]; Linv[j][j] = Linv[i][i]; Linv[j][k] = 0.0;
      Linv[k][i] =         0.0; Linv[k][j] =     0.0;    Linv[k][k] = 1.0/b1;
      #endif  /* FARGO */
      MatrixInverse(L,Linv2,3);

    /* -- Compute Acceleration and multiply Lambda^{-1} with a -- */
    
      a[IDIR] = -(p->speed[IDIR] - vg[VX1])/tau_s;
      a[JDIR] = -(p->speed[JDIR] - vg[VX2])/tau_s;
      a[KDIR] = -(p->speed[KDIR] - vg[VX3])/tau_s;

      #ifdef FARGO
      a[IDIR] +=        2.0*SB_OMEGA*p->speed[JDIR];
      a[JDIR] += (SB_Q-2.0)*SB_OMEGA*p->speed[IDIR];
      a[KDIR] += 0.0;
      #else
      a[IDIR] +=  2.0*SB_OMEGA*(p->speed[JDIR] + qOm*p->coord[IDIR]);
      a[JDIR] += -2.0*SB_OMEGA*p->speed[IDIR];
      a[KDIR] += 0.0;
      #endif  /* FARGO  */

      a1[IDIR] = Linv[0][0]*a[IDIR] + Linv[0][1]*a[JDIR] + Linv[0][2]*a[KDIR];
      a1[JDIR] = Linv[1][0]*a[IDIR] + Linv[1][1]*a[JDIR] + Linv[1][2]*a[KDIR];
      a1[KDIR] = Linv[2][0]*a[IDIR] + Linv[2][1]*a[JDIR] + Linv[2][2]*a[KDIR];

      p->speed[IDIR] += dt*a1[IDIR];
      p->speed[JDIR] += dt*a1[JDIR];
      p->speed[KDIR] += dt*a1[KDIR];

      #else  

    /* ----------------------------------------------------
       2B-[SemiImpl, Cart]. Standard Cart. semi-implicit method.
       ---------------------------------------------------- */    
      
      #if (BODY_FORCE & VECTOR)
      BodyForceVector(NULL, g, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif
      a[IDIR] = -(p->speed[IDIR] - vg[VX1])/tau_s;
      a[JDIR] = -(p->speed[JDIR] - vg[VX2])/tau_s;
      a[KDIR] = -(p->speed[KDIR] - vg[VX3])/tau_s;

      a1[IDIR] = a[IDIR]/(1.0 + 0.5*dt/tau_s);
      a1[JDIR] = a[JDIR]/(1.0 + 0.5*dt/tau_s);
      a1[KDIR] = a[KDIR]/(1.0 + 0.5*dt/tau_s);

      p->speed[IDIR] += dt*a1[IDIR];
      p->speed[JDIR] += dt*a1[JDIR];
      p->speed[KDIR] += dt*a1[KDIR];
    
      #endif /*   SHEARINGBOX   */
#endif /* PARTICLES_DUST_TIME_STEPPING == SEMI_IMPLICIT */

#if PARTICLES_DUST_TIME_STEPPING == EXP_MIDPOINT
      double xi  = dt/tau_s;
      double eAh = exp(-xi), hphi1;
      double rhs[3], den, Omega1, Omega2;

      if (xi < 1.e-8) hphi1 = (1.0 - 0.5*xi + xi*xi/6.0);
      else            hphi1 = (1.0 - eAh)/xi;
      hphi1 *= dt;

      #ifdef SHEARINGBOX
    /* ----------------------------------------------------
       2B-[ExpMid, SB]. Shearingbox, exp. midpoint method.
       ---------------------------------------------------- */    

      rhs[IDIR] = eAh*p->speed[IDIR] + hphi1*vg[VX1]/tau_s;
      rhs[JDIR] = eAh*p->speed[JDIR] + hphi1*vg[VX2]/tau_s;
      rhs[KDIR] = eAh*p->speed[KDIR] + hphi1*vg[VX3]/tau_s;

      #ifdef FARGO
      Omega1    = SB_OMEGA*hphi1;
      rhs[IDIR] += Omega1*p->speed[JDIR];
      rhs[JDIR] -= Omega1*p->speed[IDIR]*(1.0 - 0.5*SB_Q);
      rhs[KDIR] += 0.0;    /* Vertical gravity ? */

    /* -- Multiply by Inverse -- */

      Omega2 = Omega1*(1.0 - 0.5*SB_Q);
      den    = 1.0 + Omega1*Omega2;
      p->speed[IDIR] = (        rhs[IDIR] + Omega1*rhs[JDIR])/den;
      p->speed[JDIR] = (-Omega2*rhs[IDIR] +        rhs[JDIR])/den;
      p->speed[KDIR] = rhs[KDIR];

      #else
      Omega1     = SB_OMEGA*hphi1;
      rhs[IDIR] += Omega1*( p->speed[JDIR] 
                             + 2.0*SB_Q*SB_OMEGA*p->coord[IDIR]);
      rhs[JDIR] -= Omega1*p->speed[IDIR];
      rhs[KDIR] += 0.0;    /* Vertical gravity ? */

    /* -- Multiply by Inverse -- */

      den    = 1.0 + Omega1*Omega1;
      p->speed[IDIR] = (        rhs[IDIR] + Omega1*rhs[JDIR])/den;
      p->speed[JDIR] = (-Omega1*rhs[IDIR] +        rhs[JDIR])/den;
      p->speed[KDIR] = rhs[KDIR];
      #endif  /* FARGO */
      
      #else   

    /* ----------------------------------------------------
       2B-[ExpMid Cart]. Standard Cart. version (no SHEARINGBOX)
       ---------------------------------------------------- */
    
      #if (BODY_FORCE & VECTOR)
      BodyForceVector(NULL, g, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif
      
      p->speed[IDIR] = eAh*p->speed[IDIR] + hphi1*(g[IDIR] + vg[VX1]/tau_s);
      p->speed[JDIR] = eAh*p->speed[JDIR] + hphi1*(g[JDIR] + vg[VX2]/tau_s);
      p->speed[KDIR] = eAh*p->speed[KDIR] + hphi1*(g[KDIR] + vg[VX3]/tau_s);
      #endif /* SHEARINGBOX */

#endif /* DUST_TIME_STEPPING == EXP_MIDPOINT */

    /* ----------------------------------------------------
       2C. Drift by dt/2: x^{n+1/2} -> x^{n+1}
       ---------------------------------------------------- */

      p->coord[IDIR] += 0.5*dt*p->speed[IDIR];
      p->coord[JDIR] += 0.5*dt*p->speed[JDIR];
      p->coord[KDIR] += 0.5*dt*p->speed[KDIR];
      
    /* ----------------------------------------------------
       2D. Momentum feedback deposition
       ---------------------------------------------------- */

#if PARTICLES_DUST_FEEDBACK == YES

      #ifdef SHEARINGBOX
    
    /* -- 2D-1. Compute half-level velocity -- */
    
      vmid[IDIR] = 0.5*(p->speed[IDIR] + speed_old[IDIR]);
      vmid[JDIR] = 0.5*(p->speed[JDIR] + speed_old[JDIR]);
      vmid[KDIR] = 0.5*(p->speed[KDIR] + speed_old[KDIR]);

    /* -- 2D-2. Compute coordinate midpoint as  [x(n) + x(n+1)/2] -- */

      xmid[IDIR] = p->coord[IDIR];
      xmid[JDIR] = p->coord[JDIR];
      xmid[KDIR] = p->coord[KDIR];

      p->coord[IDIR] = 0.5*(coord_old[IDIR] + p->coord[IDIR]);
      p->coord[JDIR] = 0.5*(coord_old[JDIR] + p->coord[JDIR]);
      p->coord[KDIR] = 0.5*(coord_old[KDIR] + p->coord[KDIR]);
      
      Particles_GetWeights(p, p->cell, w, grid);  
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

    /* -- 2D-3 Subtract forces other than drag Force (Eq. [9] of BS10) -- */
      
      #if PARTICLES_DUST_TIME_STEPPING == SEMI_IMPLICIT || 1
      qd[IDIR] = (p->speed[IDIR] - speed_old[IDIR]);
      qd[JDIR] = (p->speed[JDIR] - speed_old[JDIR]);
      qd[KDIR] = (p->speed[KDIR] - speed_old[KDIR]);
      #ifdef FARGO
      Fc[IDIR] =        2.0*SB_OMEGA*vmid[JDIR];  
      Fc[JDIR] = (SB_Q-2.0)*SB_OMEGA*vmid[IDIR];  
      #else
      Fc[IDIR] =  2.0*SB_OMEGA*(vmid[JDIR] + qOm*p->coord[IDIR]);
      Fc[JDIR] = -2.0*SB_OMEGA*vmid[IDIR];
      #endif
      qd[IDIR] -= dt*Fc[IDIR];
      qd[JDIR] -= dt*Fc[JDIR];
      
      #elif PARTICLES_DUST_TIME_STEPPING == EXP_MIDPOINT
      qd[IDIR] = (eAh - 1.0)*speed_old[IDIR] + hphi1*vg[VX1]/tau_s;
      qd[JDIR] = (eAh - 1.0)*speed_old[JDIR] + hphi1*vg[VX2]/tau_s;
      qd[KDIR] = (eAh - 1.0)*speed_old[KDIR] + hphi1*vg[VX3]/tau_s;
      #endif  /* DUST_TIME_STEPPING */
      
      #else   /* Standard Cartesian version (no SHEARINGBOX)  */
      
      qd[IDIR] = (p->speed[IDIR] - speed_old[IDIR]);
      qd[JDIR] = (p->speed[JDIR] - speed_old[JDIR]);
      qd[KDIR] = (p->speed[KDIR] - speed_old[KDIR]);

      #endif  /*  SHEARINGBOX */

      for (n = 0; n < nelem; n++){
        qd[n] *= p->mass;
        for (k1 = -INCLUDE_KDIR; k1 <= INCLUDE_KDIR; k1++){
        for (j1 = -INCLUDE_JDIR; j1 <= INCLUDE_JDIR; j1++){
        for (i1 = -INCLUDE_IDIR; i1 <= INCLUDE_IDIR; i1++){
          dM[n][k+k1][j+j1][i+i1] += qd[n]*w[k1][j1][i1];
        }}}
      }
      
    /* -- 2D-4. Restore particle position -- */

      #ifdef SHEARINGBOX
      p->coord[IDIR] = xmid[IDIR];
      p->coord[JDIR] = xmid[JDIR];
      p->coord[KDIR] = xmid[KDIR];
      #endif

#endif /* PARTICLES_DUST_FEEDBACK == YES */ 

    /* ----------------------------------------------------
       2E. Compute time-step restriction
       ---------------------------------------------------- */
  
      DIM_LOOP(dir){
        scrh   = 0.5*(fabs(p->speed[dir]) + fabs(speed_old[dir]));
        scrh  /= 0.9*Nmax*grid->dx[dir][p->cell[dir]];
        inv_dt = MAX(inv_dt,scrh);
      } 
    }  /* End loop on particles */

  /* ----------------------------------------------------
     2F. Synchronize deposit array and sum
     ---------------------------------------------------- */

    #if PARTICLES_DUST_FEEDBACK == YES
    Particles_DepositBoundaryExchange (dM, 3, grid);
    for (dir = 0; dir < 3; dir++) {
      TOT_LOOP(k,j,i) dM_tot[dir][k][j][i] += dM[dir][k][j][i];
    }
    /* -- Divide by volume -- */
    TOT_LOOP(k,j,i) {
      double dV = grid->dV[k][j][i];

      dM_tot[IDIR][k][j][i] /= dV;
      dM_tot[JDIR][k][j][i] /= dV;
      dM_tot[KDIR][k][j][i] /= dV;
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
     2G. Set boundary conditions
     ---------------------------------------------------- */

    Particles_Boundary(d, grid);
    Particles_BoundaryExchange(d, grid);

#if SHOW_TIMING
    clock0 = clock();
#endif

  }  /* End loop on sub-cycles */

  Dts->invDt_particles = inv_dt;  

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
#endif /* GEOMETRY == CARTESIAN */

