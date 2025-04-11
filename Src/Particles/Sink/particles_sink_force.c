/*  ///////////////////////////////////// */
/*!
  \file
  \brief Tools required to calculate various gravitational forces
         for the sink particles.
  
  \author A. Mandal (amandal@aip.de)
  \date   July 25, 2023
  */ 

/* ////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
void Particles_Set_GlobalIndex(Particle *p, Grid *grid)
/*!
 *********************************************************************** */
{
  int i, j, k;
  
  i = p->cell[IDIR];
  j = p->cell[JDIR];
  k = p->cell[KDIR];
  
  p->gcell[IDIR] = grid->beg[IDIR] + (i-IBEG);
  p->gcell[JDIR] = grid->beg[JDIR] + (j-JBEG);
  p->gcell[KDIR] = grid->beg[KDIR] + (k-KBEG);
}

/* ********************************************************************* */
Particle *GatherAllParticles(Data *d, Grid *grd)
/*!
 *********************************************************************** */
{
  int          i, np_glob, nsendP;
  int          *recvcnt, *displs;
  particleNode *curr, *next;
  particleNode **pstack;
  Particle     *sendP, *totalP;


  np_glob = (int) p_nparticles;

  #ifdef PARALLEL
    nsendP = 0;

    pstack = ARRAY_1D(p_nparticles, particleNode *);

    curr = d->PHead;
    while (curr != NULL){
      next = curr->next;
      pstack[nsendP++] = curr;
      curr = next;
    }

    MPI_Allreduce(&nsendP,&np_glob,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);

    recvcnt = (int *)malloc(g_nprocs*sizeof(int));
    MPI_Allgather(&nsendP,1,MPI_INT,recvcnt,1,MPI_INT,MPI_COMM_WORLD);

    displs = ARRAY_1D(g_nprocs,int);

    displs[0] = 0;
    for (i=1; i<g_nprocs; i++) displs[i] = displs[i-1] + recvcnt[i-1];

    sendP  = ARRAY_1D(nsendP, Particle);
    totalP = ARRAY_1D(np_glob,Particle);

    for (i=0; i<nsendP; i++) sendP[i] = pstack[i]->p;

    MPI_Allgatherv(sendP,nsendP,MPI_PARTICLE,totalP,recvcnt,displs,MPI_PARTICLE,MPI_COMM_WORLD);

    FreeArray1D((void *) pstack);
    FreeArray1D((void *) recvcnt);
    FreeArray1D((void *) sendP);
    FreeArray1D((void *) displs);
  #else
    totalP = ARRAY_1D(np_glob, Particle);
    i=0;
    curr = d->PHead;
    while (curr != NULL){
      next = curr->next;
      totalP[i++] = curr->p;
      curr = next;
    }
  #endif

  return totalP;
}

/* ********************************************************************* */
void CalculateNBodyAcceleration(Data *d, Grid *grd)
/*!
 *********************************************************************** */
{
  int          i, id, id1, dir;  
  double       *xp, *xp1, rp, mp1, g, gx, gy, gz;
  double       dx, dy, dz, exc, eyc, ezc;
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

        dx = xp1[IDIR] - xp[IDIR];
        dy = xp1[JDIR] - xp[JDIR];
        dz = xp1[KDIR] - xp[KDIR];

        #if GEOMETRY == CARTESIAN /* For cartesian geometry */
        #if SINK_BOUNDARY == PERIODIC
          CorrectForPeriodicBC(&dx, &dy, &dz);
        #endif

        rp = DIM_EXPAND(dx*dx, +dy*dy, +dz*dz);
        rp = sqrt(rp);
        #else /* Other than cartesian geometry, use DIST() function */
        rp = DIST(xp[IDIR], xp[JDIR], xp[KDIR], xp1[IDIR], xp1[JDIR], xp1[KDIR]);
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

        #if SINK_BOUNDARY == PERIODIC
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
  double       g[3], *xp, *vg;
  Particle     *p;
  particleNode *curr;
  double       potm1, potp1, xm1, xp1;

  PARTICLES_LOOP(curr,d->PHead){
    p = &(curr->p);  
    xp = p->coord;

    Particles_LocateCell(xp, p->cell, grd);

    #if (BODY_FORCE == VECTOR)
    
      i = p->cell[IDIR];
      j = p->cell[JDIR];
      k = p->cell[KDIR];

      vg = ARRAY_1D(NVAR,double);
      NVAR_LOOP(nv) vg[nv] = d->Vc[nv][k][j][i];
      
      BodyForceVector(vg, g, xp[IDIR], xp[JDIR], xp[KDIR]);

      for (dir = 0; dir<3; dir++){
        p->acc[dir] += g[dir];
      }
      
      FreeArray1D((void *) vg);
    #endif

    #if (BODY_FORCE == POTENTIAL)
      for (dir=0; dir<3; dir++){
        xm1 = xp[dir] - grd->dx[dir][p->cell[dir]];
        xp1 = xp[dir] + grd->dx[dir][p->cell[dir]];
      
        if (dir == IDIR){
          potm1 = BodyForcePotential(xm1,xp[JDIR],xp[KDIR]);
          potp1 = BodyForcePotential(xp1,xp[JDIR],xp[KDIR]);
        }else if (dir == JDIR){
          potm1 = BodyForcePotential(xp[IDIR],xm1,xp[KDIR]);
          potp1 = BodyForcePotential(xp[IDIR],xp1,xp[KDIR]);
        }else if (dir == KDIR){
          potm1 = BodyForcePotential(xp[IDIR],xp[JDIR],xm1);
          potp1 = BodyForcePotential(xp[IDIR],xp[JDIR],xp1);
        }

        g[dir] = -(potp1 - potm1)/(2.*grd->dx[dir][p->cell[dir]]);
        p->acc[dir] += g[dir];
      }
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
  double       xp, yp, zp, xc, yc, zc;
  int          par_dim[3];
  long int     np_glob;
  
  min_cell_length = 1.e99;
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_soft = SINK_SOFTENING_RADIUS*min_cell_length;

  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif

  DIM_LOOP(dir){
    ResetArray3D(d->acc_p[dir],NX1_TOT,NX2_TOT,NX3_TOT,double);
  }

  for (np=0; np<np_glob; np++){
    p = &(allP[np]);

    TOT_LOOP(k,j,i){
      dx = p->coord[IDIR] - grd->x[IDIR][i];
      dy = p->coord[JDIR] - grd->x[JDIR][j];
      dz = p->coord[KDIR] - grd->x[KDIR][k];

      #if GEOMETRY == CARTESIAN
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif

      r = DIM_EXPAND(dx*dx, +dy*dy, +dz*dz);
      r = sqrt(r);
      #else
      xp = p->coord[IDIR]; xc = grd->x[IDIR][i];
      yp = p->coord[JDIR]; yc = grd->x[JDIR][j];
      zp = p->coord[KDIR]; zc = grd->x[KDIR][k];
      
      r = DIST(xp, yp, zp, xc, yc, zc);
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

      #if SINK_BOUNDARY == PERIODIC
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
  
  DIM_EXPAND(par_dim[0] = grd->nproc[IDIR] > 1;  ,
             par_dim[1] = grd->nproc[JDIR] > 1;  ,
             par_dim[2] = grd->nproc[KDIR] > 1;)


  #ifdef PARALLEL
    DIM_LOOP(dir) AL_Exchange_dim ((char *)d->acc_p[dir][0][0], par_dim, SZ);
  #endif
  
  FreeArray1D((void *) allP);
}


