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
 * This function calculates the gravitational forces on one particle due 
 * to all the other particles. It is important to note that, irrespective
 * of the chosen geomtry, the function convert to the Cartesian and
 * calculates the forces in the cartesian geomtry. These are then used to
 * solve for the equation of motion (converted into Cartesian geometry) of 
 * each particle. After that, we revert back to the chosen geomtry.
 *
 *
 *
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
 *********************************************************************** */
{

  int          i, j, k, dir, nv;
  double       g[3], gc[3], *xp, *vg;
  Particle     *p;
  particleNode *curr;
  double       potm1, potp1, xm1, xp1, dx;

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
        xm1 = xp[dir] - grd->dx[dir][p->cell[dir]];
        xp1 = xp[dir] + grd->dx[dir][p->cell[dir]];
      
        if (dir == IDIR){
          potm1 = BodyForcePotential(xm1,xp[JDIR],xp[KDIR]);
          potp1 = BodyForcePotential(xp1,xp[JDIR],xp[KDIR]);
    
          dx = 2.*grd->dx[dir][p->cell[dir]];
          
        }else if (dir == JDIR){
          potm1 = BodyForcePotential(xp[IDIR],xm1,xp[KDIR]);
          potp1 = BodyForcePotential(xp[IDIR],xp1,xp[KDIR]);
          
          #if (GEOMETRY == CARTESIAN || GEOMETRY == CYLINDRICAL)
            dx = 2.*grd->dx[dir][p->cell[dir]]; 
          #elif (GEOMETRY == POLAR || GEOMETRY == SPHERICAL)
            dx = 2.*xp[IDIR]*grd->dx[dir][p->cell[dir]]; /* (rxd\theta) */
          #endif
          
          
        }else if (dir == KDIR){
          potm1 = BodyForcePotential(xp[IDIR],xp[JDIR],xm1);
          potp1 = BodyForcePotential(xp[IDIR],xp[JDIR],xp1);
          
          #if GEOMETRY == CARTESIAN || GEOMETRY == POLAR
            dx = 2.*grd->dx[dir][p->cell[dir]];
          #elif GEOMETRY == SPHERICAL
            dx = 2.*xp[IDIR]*sin(xp[JDIR])*grd->dx[dir][p->cell[dir]];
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
 *********************************************************************** */
{
  int          i, j, k, dir;
  particleNode *curr;
  Particle     *p;
  double       dx, dy, dz;
  
  PARTICLES_LOOP(curr, d->PHead){
    p = &(curr->p);
    
    Particles_GetWeights(p, p->cell, w, grd);
    DIM_LOOP(dir) p->acc[dir] += Particles_Interpolate(d->acc_g[dir], w, p->cell)*REDUCED_G;
  }
  
}


/* ********************************************************************* */
void CalculateSinkToGasAcceleration(Data *d, Grid *grd)
/*!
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
      TO_CART_COORD(grd->x[IDIR][i], grd->x[JDIR][j], grd->x[JDIR][k], xgc, ygc, zgc);
      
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

        d->acc_p[IDIR][k][j][i] += (ax - DSIGN(dx)*fabs(exc))*p->mass;
        d->acc_p[JDIR][k][j][i] += (ay - DSIGN(dy)*fabs(eyc))*p->mass;
        d->acc_p[KDIR][k][j][i] += (az - DSIGN(dz)*fabs(ezc))*p->mass;
      #else
        d->acc_p[IDIR][k][j][i] += ax*p->mass;
        d->acc_p[JDIR][k][j][i] += ay*p->mass;
        d->acc_p[KDIR][k][j][i] += az*p->mass;
      #endif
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

