/*  ////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Functions to calculate various gravitational forces
         for the sink particles.
  
  \author A. Mandal (amandal@aip.de)
  \date   July 25, 2023
  */ 

/* /////////////////////////////////////////////////////////////// */

#include "pluto.h"


/* ********************************************************************* */
void CalculateNBodyAcceleration(Data *d, Grid *grd)
/*!
 * Compute the direct gravitational interaction between sink particles
 * (N-body self-gravity) and update their accelerations.
 *
 * For each particle, the total acceleration is obtained by summing the
 * contributions from all other particles:
 *
 * \f[
 *   \mathbf{a}_i = G \sum_{j \ne i} m_j \, \mathbf{a}(\mathbf{r}_j - \mathbf{r}_i)
 * \f]
 *
 * where a softened pairwise gravitational kernel is used to avoid
 * singular behavior at small separations. The interaction force is
 * computed in Cartesian coordinates regardless of the simulation
 * geometry.
 *
 * The gravitational kernel is defined piecewise as:
 *
 * \f[
 *   g(r) =
 *   \begin{cases}
 *     \frac{4}{r_s^2} \left( \frac{8}{3}q - \frac{48}{5}q^3 + 8q^4 \right),
 *       & 0 < q < 0.5 \\
 *     \frac{4}{r_s^2} \left( \frac{16}{3}q - 12q^2 + \frac{48}{5}q^3
 *     - \frac{8}{3}q^4 - \frac{1}{60 q^2} \right),
 *       & 0.5 \le q < 1 \\
 *     \frac{1}{r^2}, & q \ge 1
 *   \end{cases}
 * \]
 *
 * where \f$q = r/r_s\f$ and \f$r_s\f$ is the softening length based on
 * the local grid resolution.
 *
 * Periodic boundary conditions (if enabled) are enforced using the
 * minimum-image convention, and an optional Ewald correction is applied
 * to remove long-range self-interaction artifacts in periodic domains.
 *
 * The computed force is projected onto Cartesian components and directly
 * accumulated into each particle acceleration:
 *
 * \f[
 *   \frac{d\mathbf{v}_i}{dt} = G \sum_{j \ne i} m_j \mathbf{g}_{ij}
 * \f]
 *
 * The algorithm performs a full pairwise summation over all particles,
 * leading to \f$O(N^2)\f$ computational complexity.
 *
 * \note All calculations are performed in Cartesian coordinates regardless
 *       of the native geometry, and results are used directly in the
 *       particle equation of motion.
 *
 * \note Softening length is adaptive when the grid is non-uniform,
 *       ensuring resolution-dependent regularization of the force.
 *
 * \attention This routine is computationally expensive for large particle
 *            numbers due to its direct-sum nature.
 *
 * \param [in,out] d   pointer to Data structure containing particle data
 * \param [in]     grd pointer to Grid structure
 *
 *********************************************************************** */
{
  int          i, id, id1, dir;  
  double       *xp, *xp1, rp, mp1, g, gx, gy, gz;
  double       dx, dy, dz, exc, eyc, ezc;
  double       xpc, ypc, zpc, xpc1, ypc1, zpc1;
  double       r_norm, r_soft, min_cell_length;
  particleNode *curr, *next;
  Particle     *allP, *p, *p1;
  long int np_glob;

  min_cell_length=1e99;
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_soft = SINK_SOFTENING_RADIUS*min_cell_length;
  
  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  PARTICLES_LOOP(curr,d->PHead){
    p = &(curr->p);
    xp = p->coord;
    id = p->id;

    for (i=0; i<np_glob; i++){
      p1  = &(allP[i]);
      xp1 = p1->coord;
      mp1 = p1->mass;
      id1 = p1->id;
      
      if (id1 != id){
        /* Convert to the coordinates to Cartesian system for each particle
           for easiar force calculation */
        TO_CART_COORD(xp[IDIR], xp[JDIR], xp[KDIR], xpc, ypc, zpc);
        TO_CART_COORD(xp1[IDIR], xp1[JDIR], xp1[KDIR], xpc1, ypc1, zpc1);

        dx = xpc1 - xpc;
        dy = ypc1 - ypc;
        dz = zpc1 - zpc;

        #if GEOMETRY == CARTESIAN
        #if SINK_BOUNDARY == PERIODIC
          CorrectForPeriodicBC(&dx, &dy, &dz);
        #endif
        #endif

        rp = DIM_EXPAND(dx*dx, + dy*dy, + dz*dz);
        rp = sqrt(rp);
        
        #if (!UNIFORM_CARTESIAN_GRID)
          min_cell_length = 1e99;
          DIM_LOOP(dir){
            min_cell_length = MIN(min_cell_length, grd->dx[dir][p->cell[dir]]);
          }
          r_soft = SINK_SOFTENING_RADIUS*min_cell_length;
        #endif
        
        r_norm = rp/r_soft;

        if ((r_norm > 1.0e-5) && (r_norm < 0.5)){
          g = (4./POW2(r_soft))*((8./3.)*r_norm
                                -(48./5.)*POW3(r_norm)
                                + 8.*POW4(r_norm));

        }else if ((r_norm >= 0.5) && (r_norm < 1.)){

          g = (4./POW2(r_soft))*((16./3.)*r_norm 
                                - 12.*POW2(r_norm) 
                                +(48./5.)*POW3(r_norm)
                                -(8./3.)*POW4(r_norm) 
                                -(1./(60.*POW2(r_norm))));

        }else{
          g = 1./(rp*rp);
        }
      
        gx = g*dx/rp;
        gy = g*dy/rp;
        gz = g*dz/rp;

        #if (GEOMETRY == CARTESIAN) && (SINK_BOUNDARY == PERIODIC)
          EwaldCorrection(fabs(dx), fabs(dy), fabs(dz), &exc, &eyc, &ezc);

          p->acc[IDIR] += (gx - DSIGN(dx)*fabs(exc))*REDUCED_G*mp1;
          p->acc[JDIR] += (gy - DSIGN(dy)*fabs(eyc))*REDUCED_G*mp1;
          p->acc[KDIR] += (gz - DSIGN(dz)*fabs(ezc))*REDUCED_G*mp1;
        #else
          p->acc[IDIR] += gx*REDUCED_G*mp1;
          p->acc[JDIR] += gy*REDUCED_G*mp1;
          p->acc[KDIR] += gz*REDUCED_G*mp1;
          
        #endif
      }
    }
  }
  
  FreeArray1D((void *) allP);
}

/* ********************************************************************* */
void CalculateCentralAcceleration(Data *d, Grid *grd)
/*!
 * Compute the acceleration of sink particles due to an externally
 * prescribed central body force, which can be specified either as a
 * direct vector field or derived from a scalar potential.
 *
 * For each particle, the acceleration is evaluated at the particle
 * position and then converted to Cartesian components before being
 * added to the particle momentum equation:
 *
 * \f[
 *   \frac{d\mathbf{v}_p}{dt} = \mathbf{g}(\mathbf{x}_p)
 * \f]
 *
 * depending on the selected configuration:
 *
 * ---------------------------------------------------------------------
 * \b VECTOR \b body \b force
 * ---------------------------------------------------------------------
 *
 * A user-defined acceleration field is evaluated from the primitive
 * variables in the host cell:
 *
 * \f[
 *   \mathbf{g} = \mathbf{g}(\mathbf{V}, \mathbf{x})
 * \f]
 *
 * where \f$\mathbf{V}\f$ denotes the local primitive state. The force
 * is then transformed into Cartesian coordinates consistent with the
 * simulation geometry before being applied to the particle.
 *
 * ---------------------------------------------------------------------
 * \b POTENTIAL \b body \b force
 * ---------------------------------------------------------------------
 *
 * The acceleration is computed from a finite-difference approximation
 * of the gradient of a scalar potential:
 *
 * \f[
 *   g_i = - \frac{\Phi(x_i + \Delta x_i) - \Phi(x_i - \Delta x_i)}
 *                {2 \Delta x_i}
 * \f]
 *
 * where the metric-aware spacing \f$\Delta x_i\f$ depends on the adopted
 * geometry. In curvilinear coordinates, the physical spacing includes
 * geometric factors (e.g. \f$r\,d\theta\f$ or \f$r\sin\theta\,d\phi\f$)
 * to ensure consistency with the covariant derivative.
 *
 * The resulting acceleration vector is finally rotated into Cartesian
 * components before being added to the particle acceleration array.
 *
 * ---------------------------------------------------------------------
 *
 * In both cases, particle positions are first mapped to their host cell
 * indices, and all accelerations are accumulated in Cartesian form.
 *
 * \note The finite-difference stencil uses a small fixed displacement
 *       proportional to the global domain size.
 *
 * \note The routine assumes that the body force is smooth on scales
 *       comparable to the particle separation and grid resolution.
 *
 * \param [in,out] d   pointer to Data structure containing particle
 *                     information
 * \param [in]     grd pointer to Grid structure
 *
 *********************************************************************** */
{

  int          i, j, k, dir, nv;
  double       g[3], gc[3], *xp, *vg;
  Particle     *p;
  particleNode *curr;
  double       potm1, potp1, xm1, xp1, dx, dxp;
  double       ddx[3];
  
  DIM_LOOP(dir) ddx[dir] = 1.e-7*g_domLength[dir];

  PARTICLES_LOOP(curr,d->PHead){
    p = &(curr->p);  
    xp = p->coord;

    Particles_LocateCell(xp, p->cell, grd);

    #if (BODY_FORCE == VECTOR)
    
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

      vg = ARRAY_1D(NVAR, double);
      NVAR_LOOP(nv) vg[nv] = d->Vc[nv][k][j][i];
      
      BodyForceVector(vg, g, xp[IDIR], xp[JDIR], xp[KDIR]);
      
      ConvertForceToCartesian(g[IDIR], g[JDIR], g[KDIR], 
                              xp[IDIR], xp[JDIR], xp[KDIR], 
                              &gc[IDIR], &gc[JDIR], &gc[KDIR]);

      DIM_LOOP(dir){
        p->acc[dir] += gc[dir];
      }
      
      FreeArray1D((void *) vg);
    #endif

    #if (BODY_FORCE == POTENTIAL)
      for (dir=0; dir<DIMENSIONS; dir++){        
        xm1 = xp[dir] - ddx[dir];
        xp1 = xp[dir] + ddx[dir];
      
        dxp = 2.*ddx[dir];
      
        if (dir == IDIR){
          potm1 = BodyForcePotential(xm1,xp[JDIR],xp[KDIR]);
          potp1 = BodyForcePotential(xp1,xp[JDIR],xp[KDIR]);
    
          dx = dxp;
          
        }else if (dir == JDIR){
          potm1 = BodyForcePotential(xp[IDIR],xm1,xp[KDIR]);
          potp1 = BodyForcePotential(xp[IDIR],xp1,xp[KDIR]);
          
          #if (GEOMETRY == CARTESIAN || GEOMETRY == CYLINDRICAL)
            dx = dxp;
          #elif (GEOMETRY == POLAR || GEOMETRY == SPHERICAL)
            dx = xp[IDIR]*dxp; /* (r x d\theta) */
          #endif
          
          
        }else if (dir == KDIR){
          potm1 = BodyForcePotential(xp[IDIR],xp[JDIR],xm1);
          potp1 = BodyForcePotential(xp[IDIR],xp[JDIR],xp1);
          
          #if GEOMETRY == CARTESIAN || GEOMETRY == POLAR
            dx = dxp;
          #elif GEOMETRY == SPHERICAL
            dx = xp[IDIR]*sin(xp[JDIR])*dxp;
          #endif
        }

        g[dir] = -(potp1 - potm1)/dx;
      }
      ConvertForceToCartesian(g[IDIR], g[JDIR], g[KDIR],
                              xp[IDIR], xp[JDIR], xp[KDIR],
                              &gc[IDIR], &gc[JDIR], &gc[KDIR]);
      DIM_LOOP(dir) p->acc[dir] += gc[dir];
    #endif
  }
}

/* ********************************************************************* */
void CalculateGasToSinkAcceleration(Data *d, Grid *grd, double ***w)
/*!
 * Compute the gravitational acceleration exerted by the gas on sink
 * particles and update particle momenta accordingly.
 *
 * The gas-to-sink interaction is computed by summing the gravitational
 * contribution of all gas cells acting on each particle:
 *
 * \f[
 *   \mathbf{a}_p = G \sum_{i,j,k} \rho_{ijk} \, \Delta V_{ijk} \,
 *   \mathbf{a}(\mathbf{r}_{ijk} - \mathbf{r}_p)
 * \f]
 *
 * where \f$\rho_{ijk}\f$ is the gas density, \f$\Delta V_{ijk}\f$ is the
 * cell volume, and \f$\mathbf{a}\f$ is a softened gravitational kernel
 * identical to that used in the particle-to-gas coupling.
 *
 * The gravitational acceleration is computed using a spline-like softening
 * function:
 *
 * \f[
 *   a(r) =
 *   \begin{cases}
 *     \frac{4}{r_s^2} \left( \frac{8}{3}q - \frac{48}{5}q^3 + 8q^4 \right),
 *       & 0 < q < 0.5 \\
 *     \frac{4}{r_s^2} \left( \frac{16}{3}q - 12q^2 + \frac{48}{5}q^3
 *     - \frac{8}{3}q^4 - \frac{1}{60 q^2} \right),
 *       & 0.5 \le q < 1 \\
 *     \frac{1}{r^2}, & q \ge 1
 *   \end{cases}
 * \]
 *
 * where \f$q = r/r_s\f$ and \f$r_s\f$ is the local gravitational softening
 * length, defined as a multiple of the minimum cell size.
 *
 * Periodic boundary conditions are enforced in Cartesian geometry using the
 * minimum-image convention, and an optional Ewald correction is applied to
 * remove long-range periodic self-interactions.
 *
 * In the STAR sink mode, the gas force is computed by direct summation over
 * all grid cells and then applied only to the matching particle (identified
 * by unique ID). The resulting acceleration is globally reduced across MPI
 * domains before being applied.
 *
 * In CLUSTER mode, sink particles are coupled to the gas using a weighted
 * interpolation of the gas acceleration field using precomputed particle
 * shape functions.
 *
 * The gas contribution is multiplied by the reduced gravitational constant
 * \f$G_{\mathrm{red}}\f$.
 *
 * \note The routine performs a global reduction over all particles and grid
 *       cells, making it expensive for large simulations with many sinks.
 *
 * \note In STAR mode, gas variables are first converted to primitive form
 *       before force evaluation to ensure consistent density weighting.
 *
 * \param [in,out] d     pointer to Data structure containing gas and particle
 *                       variables
 * \param [in]     grd   pointer to Grid structure
 * \param [in]     w     interpolation weights for particle–mesh coupling
 *
 * \b References
 *    - General particle–mesh gravity coupling used in PLUTO sink particle
 *      modules
 *
 *********************************************************************** */
{
#if SINK_TYPE == CLUSTER
  int          i, j, k, dir;
  particleNode *curr;
  Particle     *p;
  double       dx, dy, dz;
  
  PARTICLES_LOOP(curr, d->PHead){
    p = &(curr->p);
    
    Particles_GetWeights(p, p->cell, w, grd);
    DIM_LOOP(dir) p->acc[dir] += Particles_Interpolate(d->acc_g[dir], w, p->cell)*REDUCED_G;
  }
#elif SINK_TYPE == STAR
  int          i, j, k, dir, np;
  particleNode *curNode;
  Particle     *allP, *p, *p_loc;
  double       r, r_norm, r_soft, min_cell_length;
  double       dx, dy, dz, a, ax, ay, az, exc, eyc, ezc;
  double       xpc, ypc, zpc, xgc, ygc, zgc;
  int          par_dim[3];
  long int     np_glob;
  double       dmass;
  double       ***dV = grd->dV;
  double       *xp;
  RBox         box;

  min_cell_length = 1.e99;
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_soft = SINK_SOFTENING_RADIUS*min_cell_length;

  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
  MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif

  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  ConsToPrim3D(d->Uc, d->Vc, d->flag, &box, grd);


  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    xp = p->coord;

    double acc_tot[3] = {0., 0., 0.};

    DOM_LOOP(k,j,i){
      dmass = d->Vc[RHO][k][j][i]*dV[k][j][i];

      /* Convert to Cartesian coordinate */
      TO_CART_COORD(xp[IDIR], xp[JDIR], xp[KDIR], xpc, ypc, zpc);
      TO_CART_COORD(grd->x[IDIR][i], grd->x[JDIR][j], grd->x[KDIR][k], xgc, ygc, zgc);

      dx = xgc - xpc;
      dy = ygc - ypc;
      dz = zgc - zpc;

      #if GEOMETRY == CARTESIAN
        #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
        #endif
      #endif

      r = DIM_EXPAND(dx*dx, +dy*dy, +dz*dz);
      r = sqrt(r);

      #if (!UNIFORM_CARTESIAN_GRID)
      min_cell_length = 1e99;
      DIM_LOOP(dir){
        min_cell_length = MIN(min_cell_length, grd->dx[dir][p->cell[dir]]);
      }
      r_soft = SINK_SOFTENING_RADIUS*min_cell_length;
      #endif

      r_norm = r/r_soft;

      if ((r_norm > 1.e-5) && (r_norm < 0.5)){
        a = (4./POW2(r_soft))*((8./3.)*r_norm
          - (48./5.)*POW3(r_norm)
          + 8.*POW4(r_norm));

      }else if ((r_norm >= 0.5) && (r_norm < 1.)){
        a = (4./POW2(r_soft))*((16./3.)*r_norm
          - 12.*POW2(r_norm)
          + (48./5.)*POW3(r_norm)
          - (8./3.)*POW4(r_norm)
          - (1./(60.*POW2(r_norm))));

      }else{
        a = 1./(r*r);
      }

      ax = a*dx/r;
      ay = a*dy/r;
      az = a*dz/r;

      #if GEOMETRY == CARTESIAN && SINK_BOUNDARY == PERIODIC
      EwaldCorrection(fabs(dx), fabs(dy), fabs(dz), &exc, &eyc, &ezc);

      ax = (ax - DSIGN(dx)*fabs(exc));
      ay = (ay - DSIGN(dy)*fabs(eyc));
      az = (az - DSIGN(dz)*fabs(ezc));
      #endif

      acc_tot[IDIR] += ax*dmass;
      acc_tot[JDIR] += ay*dmass;
      acc_tot[KDIR] += az*dmass;
    }

    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &(acc_tot[0]), 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif

    PARTICLES_LOOP(curNode, d->PHead){
      p_loc = &(curNode->p);
      if (p_loc->id == p->id){
        DIM_LOOP(dir) p_loc->acc[dir] += acc_tot[dir]*REDUCED_G;
      }
    }
  }

  FreeArray1D((void *) allP);
#endif
  
}


/* ********************************************************************* */
void CalculateSinkToGasAcceleration(Data *d, Grid *grd)
/*!
 * Compute the gravitational acceleration exerted by sink particles on the gas
 * and add the corresponding source term to the momentum equation.
 *
 * For each grid cell, the contribution from all sink particles is computed
 * as a softened Newtonian force:
 *
 * \f[
 *   \mathbf{a}(\mathbf{r}) = \sum_p m_p \, \mathbf{a}_p(\mathbf{r} - \mathbf{r}_p)
 * \f]
 *
 * where the particle–cell interaction is softened at small distances using a
 * spline-like kernel. The acceleration magnitude is defined piecewise as:
 *
 * \f[
 *   a(r) =
 *   \begin{cases}
 *     \frac{4}{r_s^2} \left( \frac{8}{3}q - \frac{48}{5}q^3 + 8q^4 \right), & 0 < q < 0.5 \\
 *     \frac{4}{r_s^2} \left( \frac{16}{3}q - 12q^2 + \frac{48}{5}q^3
 *     - \frac{8}{3}q^4 - \frac{1}{60 q^2} \right), & 0.5 \le q < 1 \\
 *     \frac{1}{r^2}, & q \ge 1
 *   \end{cases}
 * \]
 *
 * where \f$q = r/r_s\f$, \f$r_s\f$ is the softening radius, and
 * \f$r\f$ is the distance between particle and cell center in Cartesian
 * coordinates.
 *
 * Periodic boundary conditions (if enabled) are accounted for in Cartesian
 * geometry using the minimum image convention. In addition, an optional
 * Ewald-type correction is applied for periodic sink–gas interactions.
 *
 * The computed Cartesian acceleration is converted to the adopted geometry
 * before being accumulated into the gas momentum source term:
 *
 * \f[
 *   \frac{d\mathbf{m}}{dt} = \rho \, \mathbf{a}
 * \f]
 *
 * where the density weighting is applied via particle mass contribution.
 *
 * In non-uniform grids, the softening length is locally adapted to the
 * minimum cell size in order to preserve resolution-dependent force smoothing.
 *
 * Finally, the acceleration arrays are MPI-synchronized across domains.
 *
 * \note The particle list is gathered across MPI ranks before the force
 *       evaluation, making this operation globally coupled and potentially
 *       expensive at large particle counts.
 *
 * \param [in,out] d     pointer to Data structure containing gas variables
 *                       and particle acceleration arrays
 * \param [in]     grd   pointer to Grid structure
 *
 * \attention The routine performs an \f$O(N_p \times N_{\mathrm{zone}})\f$
 *            direct summation over particles and grid cells and may become
 *            computationally expensive for large particle ensembles.
 *
 *********************************************************************** */
{
  int          i, j, k, dir, np;
  particleNode *curNode;
  Particle     *allP, *p;
  double       r, r_norm, r_soft, min_cell_length;
  double       dx, dy, dz, a, ax, ay, az, exc, eyc, ezc;
  double       xpc, ypc, zpc, xgc, ygc, zgc;
  //double       xp, yp, zp, xc, yc, zc;
  int          par_dim[3];
  long int     np_glob;
  double       *xp;
  
  min_cell_length = 1.e99;
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_soft = SINK_SOFTENING_RADIUS*min_cell_length;

  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif

  /* Set all elements of the acceleration arrays due to particles to 0 */
  DIM_LOOP(dir){
    ResetArray3D(d->acc_p[dir],NX1_TOT,NX2_TOT,NX3_TOT,double);
  }

  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    xp = p->coord;

    TOT_LOOP(k,j,i){
      /* Convert to Cartesian coordinate */
      TO_CART_COORD(xp[IDIR], xp[JDIR], xp[KDIR], xpc, ypc, zpc);
      TO_CART_COORD(grd->x[IDIR][i], grd->x[JDIR][j], grd->x[KDIR][k], xgc, ygc, zgc);
      
      dx = xpc - xgc;
      dy = ypc - ygc;
      dz = zpc - zgc;

      #if GEOMETRY == CARTESIAN
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      #endif

      r = DIM_EXPAND(dx*dx, +dy*dy, +dz*dz);
      r = sqrt(r);

      #if (!UNIFORM_CARTESIAN_GRID)
        min_cell_length = 1e99;
        DIM_LOOP(dir){
          min_cell_length = MIN(min_cell_length, grd->dx[dir][p->cell[dir]]);
        }
        r_soft = SINK_SOFTENING_RADIUS*min_cell_length;
      #endif
      
      r_norm = r/r_soft;

      if ((r_norm > 1.e-5) && (r_norm < 0.5)){
        a = (4./POW2(r_soft))*((8./3.)*r_norm 
                              -(48./5.)*POW3(r_norm)
                              + 8.*POW4(r_norm));

      }else if ((r_norm >= 0.5) && (r_norm < 1.)){
        a = (4./POW2(r_soft))*((16./3.)*r_norm 
                                - 12.*POW2(r_norm)
                                +(48./5.)*POW3(r_norm)
                                -(8./3.)*POW4(r_norm) 
                                -(1./(60.*POW2(r_norm))));

      }else{
        a = 1./(r*r);
      }

      ax = a*dx/r;
      ay = a*dy/r;
      az = a*dz/r;

      #if GEOMETRY == CARTESIAN && SINK_BOUNDARY == PERIODIC
        EwaldCorrection(fabs(dx), fabs(dy), fabs(dz), &exc, &eyc, &ezc);

        ax = (ax - DSIGN(dx)*fabs(exc));
        ay = (ay - DSIGN(dy)*fabs(eyc));
        az = (az - DSIGN(dz)*fabs(ezc));
      #endif

      d->acc_p[IDIR][k][j][i] += ax*p->mass;
      d->acc_p[JDIR][k][j][i] += ay*p->mass;
      d->acc_p[KDIR][k][j][i] += az*p->mass;
    }
  }

  /* All the copoments of the forces are calculated assuming a Caresian geomtry.
     Now convert to the chosen geomtry */
  #if GEOMETRY != CARTESIAN
  double F1, F2, F3;
  
  TOT_LOOP(k, j, i){
    ConvertForceFromCartesian(d->acc_p[IDIR][k][j][i], 
                              d->acc_p[JDIR][k][j][i], 
                              d->acc_p[KDIR][k][j][i], 
                              grd->x[IDIR][i], grd->x[JDIR][j], grd->x[KDIR][k], 
                              &F1, &F2, &F3);

    d->acc_p[IDIR][k][j][i] = F1;
    d->acc_p[JDIR][k][j][i] = F2;
    d->acc_p[KDIR][k][j][i] = F3;
  }
  #endif
     
  DIM_EXPAND(par_dim[0] = grd->nproc[IDIR] > 1;  ,
             par_dim[1] = grd->nproc[JDIR] > 1;  ,
             par_dim[2] = grd->nproc[KDIR] > 1;)


  #ifdef PARALLEL
    DIM_LOOP(dir) AL_Exchange_dim ((char *)d->acc_p[dir][0][0], par_dim, SZ);
  #endif
  
  FreeArray1D((void *) allP);
}

/* ********************************************************************* */
void SinkAddDirectForces(Data *d, Grid *grid, double ***w)
/*!
 * Compute and add all direct accelerations acting on sink particles.
 *
 * Depending on the enabled compile-time options, this routine evaluates:
 *
 * - sink-sink gravitational interaction (N-body force),
 * - gas-to-sink gravitational acceleration,
 * - external/body-force acceleration.
 *
 * The resulting accelerations are accumulated in the particle acceleration
 * array `p->acc`.
 *
 * \param [in,out] d     Pointer to PLUTO data structure.
 * \param [in]     grid  Pointer to grid structure.
 * \param [in]     w     Interpolation weights used for gas-to-sink force
 *                       calculation.
 *********************************************************************** */
{
  #if (NBODY_FORCE)
  CalculateNBodyAcceleration(d, grid);
  #endif

  #if (GAS_TO_SINK_FORCE)
  CalculateGasToSinkAcceleration(d, grid, w);
  #endif

  #if (SINK_BODY_FORCE)
  CalculateCentralAcceleration(d, grid);
  #endif
}


#if INDIRECT_TERMS
/* ********************************************************************* */
void AddIndirectGasToSink(Data *d, Grid *grid)
/*!
 * Add the indirect acceleration produced by the gas on sink particles.
 *
 * This routine applies the acceleration associated with the acceleration
 * of the non-inertial reference frame induced by the gas distribution.
 * The indirect acceleration is added to the particle indirect acceleration
 * array `p->acc_ind`.
 *
 * \param [in,out] d     Pointer to PLUTO data structure.
 * \param [in]     grid  Pointer to grid structure.
 *********************************************************************** */
{
  particleNode *curr;
  Particle *p;
  int dim;

  PARTICLES_LOOP(curr, d->PHead){
    p = &(curr->p);
    DIM_LOOP(dim) p->acc_ind[dim] += d->Id_cart[dim]*REDUCED_G;
  }
}

/* ********************************************************************* */
void AddIndirectSinkToSink(Data *d, Grid *grid)
/*!
 * Add the indirect acceleration produced by sink particles on other sinks.
 *
 * This routine accounts for the acceleration of the reference frame due
 * to the collective gravitational influence of sink particles. The
 * resulting indirect acceleration is accumulated in `p->acc_ind`.
 *
 * \param [in,out] d     Pointer to PLUTO data structure.
 * \param [in]     grid  Pointer to grid structure.
 *********************************************************************** */
{
  particleNode *curr;
  Particle *p;
  int dim;

  PARTICLES_LOOP(curr, d->PHead){
    p = &(curr->p);
    DIM_LOOP(dim) p->acc_ind[dim] += d->Ip_cart[dim]*REDUCED_G;
  }
}

/* ********************************************************************* */
void AddIndirectForcesOnSink(Data *d, Grid *grid)
/*!
 * Compute and add all enabled indirect accelerations acting on sink
 * particles.
 *
 * Depending on the selected compile-time options, this routine computes:
 *
 * - the indirect acceleration generated by sink particles,
 * - the sink self-indirect contribution,
 * - the sink-to-sink indirect acceleration,
 * - the gas-to-sink indirect acceleration.
 *
 * All indirect contributions are accumulated in the particle indirect
 * acceleration array `p->acc_ind`.
 *
 * \param [in,out] d     Pointer to PLUTO data structure.
 * \param [in]     grid  Pointer to grid structure.
 *********************************************************************** */
{
#if INDIRECT_SINK
  CalculateSinkIndirectTerm(d, grid);

  #if INDIRECT_SINK_SELF
    CalculateSinkSelfIndirect(d, grid);
  #endif
  #if INDIRECT_SINK_TO_SINK
    AddIndirectSinkToSink(d, grid);
  #endif
  #if INDIRECT_GAS_TO_SINK
    AddIndirectGasToSink(d, grid);
  #endif
#endif
}

#endif
