/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Dust particle mover in non-Cartesian (curvilinear) coordinates

  In polar coordinates, particle coordinate and position corresponds to
  - <tt> p->coord = (R,  phi,  z) </tt> 
  - <tt> p->speed = (vR, vphi, vz) </tt>

  In spherical,
  - <tt> p->coord = (r,  theta,  phi) </tt> 
  - <tt> p->speed = (vr, vtheta, vphi) </tt>


  \authors A. Mignone (mignone@ph.unito.it)\n

  \b References
    - "A PARTICLE MODULE FOR THE PLUTO CODE: III - DUST"\n
       Mignone, Flock \& Vaidya, ApJS (2019) 244:38


  \date  Nov 23, 2020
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
  double vg[256], a[3], qd[3], dv_drag[3], g[3], scrh;
  double vmid[3], xmid[3];
  double dt0, dt_half, inv_dtp, tau_s;
  double speed_old[3], coord_old[3];
  #if (GEOMETRY == CYLINDRICAL) || (GEOMETRY == POLAR)
  double R,  phi,  z;
  double vR, lphi, vz;
  double lphi0, lphi2_h;
  #elif GEOMETRY == SPHERICAL
  double r, th, phi;
  double vr, lth, lphi;
  double lth0, lth2_h, lphi0, lphi2_h;
  double s, c, rs, s2, r2;
  #endif
  static double ***w;       /* Particle weights */
  static double ***lphi_g;  /* Gas (specific) angular momentum */
  static Data_Arr dM, dM_tot, Fdust0;
  
  particleNode *CurNode;
  Particle *p;
  
  #if PARTICLES_DUST_TIME_STEPPING != EXP_MIDPOINT
    #error Non-Cartesian geometries work only with EXP_MIDPOINT method
  #endif

#if SHOW_TIMING
  clock_t clock_beg = clock(), clock0;
#endif

  Boundary (d, ALL_DIR, grid);

/* --------------------------------------------------------
   0. Allocate memory and compute auxiliary grid arrays.
   -------------------------------------------------------- */
  
  if (w == NULL){
    w      = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
    dM_tot = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
    dM     = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
    Fdust0 = ARRAY_4D(nelem, NX3_TOT, NX2_TOT, NX1_TOT, double);
    lphi_g = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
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

  TOT_LOOP(k,j,i){
    #if (GEOMETRY == CYLINDRICAL) || (GEOMETRY == POLAR)
    R = grid->x[IDIR][i];
    lphi_g[k][j][i] = d->Vc[iVPHI][k][j][i]*R;
    #elif GEOMETRY == SPHERICAL
    r = grid->x[IDIR][i];
    s = grid->s[j];
    lphi_g[k][j][i] = d->Vc[iVPHI][k][j][i]*DIM_EXPAND(r, *s, *1.0);
    #endif
  }

/* ---------------------------------------------------------
   1. Initialize sub-cycling
   --------------------------------------------------------- */

  dt0    = dt;      /* Save initial time step */

  inv_dtp = 1.e-18;
/*  nsub   = ceil(dt*Dts->invDt_particles);  Disabled */
  Dts->Nsub_particles = nsub = 1; /* =  nsub */
  dt      = dt/(double)nsub;
  dt_half = 0.5*dt;

/* --------------------------------------------------------
   2. Advance particles
   -------------------------------------------------------- */

  Dts->invDt_particles = 1.e-38;
  for (ncycle = 0; ncycle < nsub; ncycle++){

if (nsub > 1){
  printLog ("! Particles_Dust_Update(): nsub = %d\n",nsub);
  QUIT_PLUTO(1);  
}

    for (dir = 0; dir < nelem; dir++) TOT_LOOP(k,j,i) dM[dir][k][j][i] = 0.0;

    PARTICLES_LOOP(CurNode, d->PHead){
      p = &(CurNode->p);


/* $$$$$ Test reversibility $$$$$ 
double pcoord[3], pspeed[3];
int    condition = (p->id == 45192) && (g_stepNumber == 1100);
int reverse = 0;
if (condition){
  for (dir = 0; dir < 3; dir++) pcoord[dir] = p->coord[dir];
  for (dir = 0; dir < 3; dir++) pspeed[dir] = p->speed[dir];
}
Repeat:
*/

      for(dir = 0; dir < 3; dir++){
        speed_old[dir] = p->speed[dir];  
        coord_old[dir] = p->coord[dir];  
      }

    /* ----------------------------------------------------
       2A. Drift by dt/2:  x1(n) --> x1(n+1/2) 
                           x2(n) --> x2(n+1/2) 
                           x3(n) --> x3(n+1/2) 
       ---------------------------------------------------- */

      #if GEOMETRY == CYLINDRICAL
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      z   = p->coord[JDIR]; vz   = p->speed[JDIR];
      phi = p->coord[KDIR]; lphi = p->speed[KDIR]*R; 

      R   += dt_half*vR; 
      z   += dt_half*vz;
      phi += dt_half*lphi/(R*R); 

      p->coord[IDIR]= R; 
      p->coord[JDIR]= z; 
      p->coord[KDIR]= phi;
      #elif GEOMETRY == POLAR
      R   = p->coord[IDIR]; vR   = p->speed[IDIR];
      phi = p->coord[JDIR]; lphi = p->speed[JDIR]*R; 
      z   = p->coord[KDIR]; vz   = p->speed[KDIR];

      R   += dt_half*vR;
      phi += dt_half*lphi/(R*R);
      z   += dt_half*vz;

      p->coord[IDIR]= R; 
      p->coord[JDIR]= phi; 
      p->coord[KDIR]= z;
      #elif GEOMETRY == SPHERICAL
      r    = p->coord[IDIR]; 
      th   = p->coord[JDIR]; s  = sin(th); rs = r*s;  
      phi  = p->coord[KDIR]; 
      vr   = p->speed[IDIR];
      lth  = p->speed[JDIR]*r;
      lphi = p->speed[KDIR]*r*s;

      r   += dt_half*vr;     r2 = r*r; 
      th  += dt_half*lth/r2; s  = sin(th); rs = r*s; s2 = s*s; c = cos(th);
      phi += dt_half*lphi/(r2*s2);
      
      p->coord[IDIR]= r; 
      p->coord[JDIR]= th; 
      p->coord[KDIR]= phi;
      #endif

    /* ----------------------------------------------------
       2B. Compute weights at x^{n+1/2} and interpolate
           gas velocity at particle position.
           Note: some velocities store the value of the
                 corresponding angular momentum.
       ---------------------------------------------------- */

      Particles_GetWeights(p, p->cell, w, grid);  
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

      #if PARTICLES_SHAPE >= 0

      vg[RHO] = Particles_Interpolate(d->Vc[RHO], w, p->cell); 
      #if (GEOMETRY == CYLINDRICAL) || (GEOMETRY == SPHERICAL)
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
      #if (GEOMETRY == CYLINDRICAL) || (GEOMETRY == POLAR)
      vg[iVPHI] *= p->coord[IDIR];
      #elif GEOMETRY == SPHERICAL
      vg[iVPHI] *= p->coord[IDIR]*sin(p->coord[JDIR]);
      #endif

      #endif  /* PARTICLES_SHAPE >= 0 */

    /* ----------------------------------------------------
       2C. Compute particle stopping time.
       ---------------------------------------------------- */

      #if PARTICLES_DUST_STOPPING_TIME == USERDEF
      tau_s = Particles_Dust_StoppingTime (vg, p); /* Particle stopping time */
      #else
      tau_s = p->tau_s; /* Particle stopping time */
      #endif
 
    /* ----------------------------------------------------
        2D. Compute gravity at half time level
            and integrator coefficients.
            Note that in the limit tau_s << dt:
                  eAh -> 0, hphi1 --> 1/tau_s

            Note: in the small dt limit we have
                  eAh   = 1.0;  hphi1 = dt;

            Taylor expansion is used in this limit:
            if (dt < tau_s) {
              hphi1 = dt*(1.0 - 0.5*dt/tau_s + dt*dt/(6.0*tau_s*tau_s));
            }
       ---------------------------------------------------- */

      #if (BODY_FORCE & VECTOR)
      BodyForceVector(NULL, g, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif

      double xi  = dt/tau_s;
      double eAh = exp(-xi), hphi1;

      if (xi < 1.e-8) hphi1 = (1.0 - 0.5*xi + xi*xi/6.0);
      else            hphi1 = (1.0 - eAh)/xi;
      hphi1 *= dt;

    /* ----------------------------------------------------
       2E. Kick by full step and drift by dt/2
           v(n), l(n) --> v(n+1), l(n+1)

          Note: dv_drag[] represents the velocity variation
          of the particle, after deducting nonfrictional
          forces [see comment before Eq. (21)].
       ---------------------------------------------------- */

      #if GEOMETRY == CYLINDRICAL

    /* ----------------------------------------------------
       2E-[Cyl 1]. Kick by full step:
                   vR(n) --> vR(n+1)
                   vz(n) --> vz(n+1)  
                   l(n)  --> l(n+1)
       ---------------------------------------------------- */

      dv_drag[IDIR] = (eAh-1.0)*vR   + hphi1*vg[VX1]/tau_s;
      dv_drag[JDIR] = (eAh-1.0)*vz   + hphi1*vg[VX2]/tau_s;
      dv_drag[KDIR] = (eAh-1.0)*lphi + hphi1*vg[VX3]/tau_s;

      vz      = eAh*vz   + hphi1*(g[JDIR] + vg[VX2]/tau_s);
      lphi0   = lphi;
      lphi    = eAh*lphi + hphi1*(g[KDIR]*R + vg[VX3]/tau_s);
      lphi2_h = 0.5*(lphi*lphi + lphi0*lphi0);

      vR     = eAh*vR + hphi1*(g[IDIR] + lphi2_h/(R*R*R) + vg[VX1]/tau_s);

    /* ------------------------------------------
       2E-[Cyl 2]. Drift for dt/2:
                   R(n+1/2)   --> R(n+1)
                   z(n+1/2)   --> z(n+1)
                   phi(n+1/2) --> phi(n+1)
      ------------------------------------------- */

      p->coord[IDIR] += dt_half*vR;
      p->coord[JDIR] += dt_half*vz;
      p->coord[KDIR] += dt_half*lphi/(R*R);

    /* -- Redefine velocity in terms of ang. momentum -- */

      p->speed[IDIR] = vR;
      p->speed[JDIR] = vz;
      p->speed[KDIR] = lphi/p->coord[IDIR];

      #elif GEOMETRY == POLAR

    /* ------------------------------------------
       2E-[Pol 1]. Kick by full step:
                   vR(n) --> vR(n+1)
                   l(n)  --> l(n+1)
                   vz(n) --> vz(n+1)  
       ------------------------------------------ */

      dv_drag[IDIR] = (eAh-1.0)*vR   + hphi1*vg[VX1]/tau_s;
      dv_drag[JDIR] = (eAh-1.0)*lphi + hphi1*vg[VX2]/tau_s;
      dv_drag[KDIR] = (eAh-1.0)*vz   + hphi1*vg[VX3]/tau_s;
      
      vz     = eAh*vz   + hphi1*(g[KDIR] + vg[VX3]/tau_s);
      lphi0  = lphi;
      lphi   = eAh*lphi + hphi1*(g[JDIR]*R + vg[VX2]/tau_s);
      lphi2_h = 0.5*(lphi*lphi + lphi0*lphi0);
      
      vR     = eAh*vR   + hphi1*(g[IDIR] + lphi2_h/(R*R*R)
                                         + vg[VX1]/tau_s);

    /* ------------------------------------------
       2E-[Pol 2]. Drift for dt/2:
                   R(n+1/2)   --> R(n+1)
                   phi(n+1/2) --> phi(n+1)
                   z(n+1/2)   --> z(n+1)
      ------------------------------------------- */

      p->coord[IDIR] += dt_half*vR;
      p->coord[JDIR] += dt_half*lphi/(R*R);
      p->coord[KDIR] += dt_half*vz;

    /* -- Redefine velocity in terms of ang. momentum -- */

      p->speed[IDIR] = vR;
      p->speed[JDIR] = lphi/p->coord[IDIR];
      p->speed[KDIR] = vz;

      #elif GEOMETRY == SPHERICAL
    /* ------------------------------------------
       2E-[Sph 1]. Kick by full step:
                   vr(n)   --> vr(n+1)
                   vth(n)  --> vth(n+1)
                   vphi(n) --> vphi(n+1)  
       ------------------------------------------ */

      dv_drag[IDIR] = (eAh-1.0)*vr   + hphi1*vg[VX1]/tau_s;
      dv_drag[JDIR] = (eAh-1.0)*lth  + hphi1*vg[VX2]*r/tau_s;
      dv_drag[KDIR] = (eAh-1.0)*lphi + hphi1*vg[VX3]/tau_s;

      lphi0   = lphi;
      lphi    = eAh*lphi + hphi1*(rs*g[KDIR] + vg[VX3]/tau_s); /* ! vg[VX3] = lphi_g */
      lphi2_h = 0.5*(lphi*lphi + lphi0*lphi0);

      lth0 = lth;
      lth  = eAh*lth + hphi1*(  lphi2_h*c/(rs*rs*s)
                              + r*g[JDIR] + vg[VX2]*r/tau_s);
      lth2_h = 0.5*(lth*lth + lth0*lth0);

      vr  = eAh*vr + hphi1*(  (lth2_h + lphi2_h/s2)/(r2*r)
                             + g[IDIR] + vg[VX1]/tau_s);

    /* ------------------------------------------
       2E-[Sph 2]. Drift by dt/2:
                   r(n+1/2)   --> r(n+1)
                   th(n+1/2)  --> th(n+1)
                   phi(n+1/2) --> phi(n+1)
      ------------------------------------------- */

      p->coord[IDIR] += dt_half*vr;
      p->coord[JDIR] += dt_half*lth/(r*r);
      p->coord[KDIR] += dt_half*lphi/(r*r*s*s);

    /* -- Redefine velocity in terms of ang. momentum -- */

      r  = p->coord[IDIR];
      th = p->coord[JDIR]; s  = sin(th);
      p->speed[IDIR] = vr;
      p->speed[JDIR] = lth/r;
      p->speed[KDIR] = lphi/(r*s);
      #endif

/* $$$$$ Test reversibility $$$$$ 
if (condition){
  if (reverse == 0){
    dt *= -1.0;
    reverse = 1;
    goto Repeat;
  }

  printLog ("dpcoord[IDIR] = %18.12e;\n",p->coord[IDIR]-pcoord[IDIR]);
  printLog ("dpcoord[JDIR] = %18.12e;\n",p->coord[JDIR]-pcoord[JDIR]);
  printLog ("dpcoord[KDIR] = %18.12e;\n",p->coord[KDIR]-pcoord[KDIR]);
  printLog ("dpspeed[IDIR] = %18.12e;\n",p->speed[IDIR]-pspeed[IDIR]);
  printLog ("dpspeed[JDIR] = %18.12e;\n",p->speed[JDIR]-pspeed[JDIR]);
  printLog ("dpspeed[KDIR] = %18.12e;\n",p->speed[KDIR]-pspeed[KDIR]);
  printLog ("eAh, vR/tau   = %12.6e, %12.6e, tau_s = %12.6e\n",
          eAh, vg[VX2]/tau_s, tau_s);
exit(1);
}
*/

    /* ----------------------------------------------------
       2F. Feedback contribution: deposit momentum change
           due to drag term only (dv_drag[]).
      ----------------------------------------------------- */

      #if PARTICLES_DUST_FEEDBACK == YES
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

      qd[IDIR] = p->mass*dv_drag[IDIR];
      qd[JDIR] = p->mass*dv_drag[JDIR];
      qd[KDIR] = p->mass*dv_drag[KDIR];

      for (n = 0; n < nelem; n++){
        for (k1 = -INCLUDE_KDIR; k1 <= INCLUDE_KDIR; k1++){
        for (j1 = -INCLUDE_JDIR; j1 <= INCLUDE_JDIR; j1++){
        for (i1 = -INCLUDE_IDIR; i1 <= INCLUDE_IDIR; i1++){
          dM[n][k+k1][j+j1][i+i1] += qd[n]*w[k1][j1][i1];
        }}}
      }
      
      p->coord[IDIR] = xmid[IDIR];
      p->coord[JDIR] = xmid[JDIR];
      p->coord[KDIR] = xmid[KDIR];
      #endif  /* PARTICLES_DUST_FEEDBACK == YES */

    /* --  Check if a particle has crossed more than 2 cells -- */

      DIM_LOOP(dir) {
        double dx = (p->coord[dir] - coord_old[dir])/grid->dx[dir][2];
        if (fabs(dx) > 1.95){
          printLog ("! Particles_Dust_Update():");
          printLog (" particle has crossed %f cell, dir = %d\n",
                dx, dir);
          Particles_Display(p);
          printLog ("Initial coordinate = %f  %f  %f\n",
                  coord_old[IDIR], coord_old[JDIR], coord_old[KDIR]);
          QUIT_PLUTO(1);
        }
      }  
      
    /* ----------------------------------------------------
       2G. Compute time step restriction
      ----------------------------------------------------- */
  
      DIM_LOOP(dir){
        scrh    = 0.5*(fabs(p->speed[dir]) + fabs(speed_old[dir]));
        scrh   /= 0.9*Nmax*grid->dx[dir][p->cell[dir]];
        inv_dtp = MAX(inv_dtp,scrh);
      }
      
    }  /* End loop on particles */

  /* ------------------------------------------------------
     2H. Synchronize deposit arrays, and sum contributions
         from each cycle.
     ------------------------------------------------------ */

    #if PARTICLES_DUST_FEEDBACK == YES
    Particles_DepositBoundaryExchange (dM, 3, grid);
    for (dir = 0; dir < 3; dir++) {
      TOT_LOOP(k,j,i) dM_tot[dir][k][j][i] += dM[dir][k][j][i];
    }
    #endif
   
  /* ----------------------------------------------------
     2I. Set boundary conditions
     ---------------------------------------------------- */

    Particles_Boundary(d, grid);
    Particles_BoundaryExchange(d, grid);

#if SHOW_TIMING
    clock0 = clock();
#endif

  }  /* End loop on sub-cycles */

/* ----------------------------------------------------------
   3. Compute final feedback array Fcr at t(n+1/2)
      needed during the fluid corrector step.
   ---------------------------------------------------------- */
  
#if PARTICLES_DUST_FEEDBACK == YES  
  TOT_LOOP(k,j,i) {
    double dV = grid->dV[k][j][i];

    dM_tot[IDIR][k][j][i] /= dV;
    dM_tot[JDIR][k][j][i] /= dV;
    dM_tot[KDIR][k][j][i] /= dV;

    #if GEOMETRY == CYLINDRICAL
    R = grid->x[IDIR][i];
    dM_tot[KDIR][k][j][i] /= R;
//print ("%d  dF3 = %f\n",i,dM_tot[KDIR][k][j][i]/dt0);
    #endif

    #if GEOMETRY == POLAR
    R = grid->x[IDIR][i];
    dM_tot[JDIR][k][j][i] /= R;
    #endif

    #if GEOMETRY == SPHERICAL
    r = grid->x[IDIR][i];
    s = grid->s[j];
    dM_tot[KDIR][k][j][i] /= DIM_EXPAND(r, *s, *1.0);
    #endif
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
#endif  /* PARTICLES_DUST_FEEDBACK == YES */

  
  Dts->invDt_particles = inv_dtp;  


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
