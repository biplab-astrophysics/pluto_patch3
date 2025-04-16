/* //////////////////////////////////////// */
/*!
  \brief Algotirhms to create sink particles and accrete matter
         for already existing sinks
  
  \author A. Mandal (amandal@aip.de)
  \date   July 25, 2023
  */
/* /////////////////////////////////////// */

#include "pluto.h"

#ifndef SINK_CHECK_MIN_POT
  #define SINK_CHECK_MIN_POT           YES
#endif

#ifndef SINK_CHECK_CONVERGING_FLOW
  #define SINK_CHECK_CONVERGING_FLOW   YES
#endif

#ifndef SINK_CHECK_JEANS_VIRIAL
  #define SINK_CHECK_JEANS_VIRIAL      YES
#endif

#ifndef SINK_CHECK_NEGATIVE_ENERGY
  #define SINK_CHECK_NEGATIVE_ENERGY   YES
#endif

#ifndef SINK_SYMMETRIC_MERGE
  #define SINK_SYMMETRIC_MERGE         YES
#endif

#ifndef SINK_MERGING
  #define SINK_MERGING                 NO
#endif

/* ********************************************************************* */
void SinkCreate(Data *d, Grid *grd)
/*!
 *********************************************************************** */
{
  int          i, j, k, m, i1, j1, k1, ii1, jj1, kk1, dir, np, status;
  int          ncells_in_vol, check_radius;
  int          uniform;
  double       dx, dy, dz, *x, *y, *z, ***dvol;
  double       rad, r_acc, min_cell_length=1e99;
  double       dens_thresh_factor, dens_thresh, dens, dens_loc, pres, cs2, vrad, gpot, mass, dm, gamma;
  double       check_radius_sqr, vxcm_in_vol, vycm_in_vol, vzcm_in_vol, dVol;
  double       mass_in_vol, ekin_in_vol, etherm_in_vol, emag_in_vol, maxgpot_in_vol, egravdeltapot_in_vol;
  Particle     *allP, *p, *p_loc, newP;
  particleNode *currNode;
  int          create_sink;
  double       dens_threshold_manual;
  long int     np_glob;
  
  static double *v;
  
  if (v ==  NULL) v = ARRAY_1D(NVAR, double);

  dens_threshold_manual = SINK_DENSITY_THRESHOLD/UNIT_DENSITY;

  /* determine whether grid is uniform or not */
  for (dir=0; dir<DIMENSIONS; dir++){
    if (grd->uniform[dir] == 1){ 
      uniform *= 1;
    }else{
      uniform *= 0;
    }
  }
  
  /* find minimum cell length */
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
  
  /* Find density threshold pre-factor */
  dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*pow(r_acc,2.0));

  Boundary(d, 0, grd);
  
  /* Gather global particles info */
  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  x = grd->x[IDIR];
  y = grd->x[JDIR];
  z = grd->x[KDIR];
  
  dvol = grd->dV;
  
  
  DOM_LOOP(k,j,i){
    dens = d->Vc[RHO][k][j][i];
    
    if (dens <= dens_threshold_manual) continue;
    
    #if (EOS == IDEAL)
      cs2 = g_gamma*d->Vc[PRS][k][j][i]/dens;
    #elif (EOS == ISOTHERMAL)
      cs2 = POW2(g_isoSoundSpeed);
    #elif (EOS == POLYTROPIC)
      gamma = Gamma(dens);
      cs2 = gamma*d->Vc[PRS][k][j][i]/dens;
    #elif (EOS == PVTE_LAW)
      v[RHO] = d->Vc[RHO][k][j][i];
      v[PRS] = d->Vc[PRS][k][j][i];
      gamma = Gamma1(v);
      cs2 = gamma*(d->Vc[PRS][k][j][i]/dens);
    #else
      #error Sink particle module is not compartible with the selected EOS.
    #endif
    
    /* If not uniform cartesian geometry, the cell size varies with position.
       So, we have to calculate the r_acc for each cell as well as the density threshold */
    #if !UNIFORM_CARTESIAN_GRID
      min_cell_length = MIN(grd->dx[IDIR][i],
                        MIN(grd->dx[JDIR][j],
                            grd->dx[KDIR][k]));
     r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
     dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*POW2(r_acc));
    #endif
    
    dens_thresh = dens_thresh_factor*cs2;
    
    /* if cell density <= Jeans density threshold skip the rest */
    if (dens <= dens_thresh) continue;

    create_sink = YES;
    
    /* check for existing particles in the range of this cell */
    
    for (np=0; np<np_glob; np++){
      p  = &(allP[np]);
      
      dx = grd->x[IDIR][i] - p->coord[IDIR];
      dy = grd->x[JDIR][j] - p->coord[JDIR];
      dz = grd->x[KDIR][k] - p->coord[KDIR];
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      rad = sqrt(dx*dx + dy*dy + dz*dz);
      
      /* Does this radius falls into 2x times the accretion radius of the existing particle? */
      if (rad <= 2.*r_acc){
        create_sink = NO;
      }   
    }

    /* if create_sink = NO skip the rest */
    if (create_sink == NO) continue;
    
    /* check for convergeing-flow */
    
    #if (SINK_CHECK_CONVERGING_FLOW)
    for (k1=-1; k1<=1; k1++){
      for (j1=-1; j1<=1; j1++){
        for (i1=-1; i1<=1; i1++){
        
          /* if the grid is uniform */
          if (uniform){
            rad = sqrt((double)(i1*i1 + j1*j1 + k1*k1));
          
            if (rad > 0.){
              vrad = (i1*(d->Vc[VX1][k+k1][j+j1][i+i1] - d->Vc[VX1][k][j][i]) + 
                      j1*(d->Vc[VX2][k+k1][j+j1][i+i1] - d->Vc[VX2][k][j][i]) + 
                      k1*(d->Vc[VX3][k+k1][j+j1][i+i1] - d->Vc[VX3][k][j][i]))/rad;
              if (vrad > 0.){
                create_sink = NO;
                //break;
              }
            }
          }else{ /* for non-uniform grid */
            dx = fabs(x[i+i1] - x[i]);
            dy = fabs(y[j+j1] - y[j]);
            dz = fabs(z[k+k1] - z[k]);
            
            rad = sqrt(dx*dx + dy*dy + dz*dz);
          
            if (rad > 0.){
              vrad = (i1*(d->Vc[VX1][k+k1][j+j1][i+i1] - d->Vc[VX1][k][j][i])*dx + 
                      j1*(d->Vc[VX2][k+k1][j+j1][i+i1] - d->Vc[VX2][k][j][i])*dy + 
                      k1*(d->Vc[VX3][k+k1][j+j1][i+i1] - d->Vc[VX3][k][j][i])*dz)/rad;
              if (vrad > 0.){
                create_sink = NO;
                //break;
              }
            }
          
          } /*end uniform condition */
        } /* end i1 loop */
      } /* end j1 loop */
    } /* end k1 loop */

    #endif

    if (create_sink == NO) continue;

         
    /* check for potential minimum */
    #if (SINK_CHECK_MIN_POT)
    check_radius = 2;
    check_radius_sqr = POW2((double)check_radius + 1.0);
    ncells_in_vol = 1;
    gpot = d->Gpot[k][j][i];
    
    for (k1 = -check_radius; k1 <= check_radius; k1++){
      for (j1 = -check_radius; j1 <= check_radius; j1++){
        for (i1 = -check_radius; i1 <= check_radius; i1++){
          if ((i1*i1 + j1*j1 + k1*k1) <= check_radius_sqr){
            if (((d->Gpot[k+k1][j+j1][i+i1]-gpot)/fabs(gpot)) < -1e-4) create_sink = NO;
            
            ncells_in_vol += 1;
          }
        }
      }
    }
    #endif

    if (create_sink == NO) continue;

    #if (SINK_CHECK_JEANS_VIRIAL || SINK_CHECK_NEGATIVE_ENERGY)
    /* check for Jeans conditions and total energy */
    etherm_in_vol = 0.0;
    vxcm_in_vol   = 0.0;
    vycm_in_vol   = 0.0;
    vzcm_in_vol   = 0.0;
    mass_in_vol   = 0.0;
    maxgpot_in_vol = d->Gpot[k][j][i];
    dVol = 0.0;
    
    for (k1 = -check_radius; k1 <= check_radius; k1++){
      for (j1 = -check_radius; j1 <= check_radius; j1++){
        for (i1 = -check_radius; i1 <= check_radius; i1++){
          if ((i1*i1 + j1*j1 + k1*k1) <= check_radius_sqr){
          
            ii1 = i1 + i;
            jj1 = j1 + j;
            kk1 = k1 + k;
            
            dens_loc = d->Vc[RHO][kk1][jj1][ii1];
            
            dm = dens_loc*dvol[kk1][jj1][ii1];
            
            #if (EOS == IDEAL)
              etherm_in_vol += 1.0*d->Vc[PRS][kk1][jj1][ii1]*dvol[kk1][jj1][ii1];
            
            #elif (EOS == ISOTHERMAL)
              etherm_in_vol += 1.0*dens_loc*POW2(g_isoSoundSpeed)*dvol[kk1][jj1][ii1];
            
            #elif (EOS == POLYTROPIC)
              etherm_in_vol += 1.0*d->Vc[PRS][kk1][jj1][ii1]*dvol[kk1][jj1][ii1];
            
            #elif (EOS == PVTE_LAW)
              //v[RHO] = dens_loc;
              //v[PRS] = d->Vc[PRS][kk1][jj1][ii1];
              /* get temperature from denisty and pressure */
              //GetPV_Temperature(v, &T);
              /* get internal energy from temperature and density */
              ethrm_in_vol += 1.0*d->Vc[PRS][kk1][jj1][ii1]*dvol[kk1][jj1][ii1];
            #else
              #error Sink particle module is not compartible with the selected EOS.
            #endif
            
            vxcm_in_vol += d->Vc[VX1][kk1][jj1][ii1]*dm;
            vycm_in_vol += d->Vc[VX2][kk1][jj1][ii1]*dm;
            vzcm_in_vol += d->Vc[VX3][kk1][jj1][ii1]*dm;
            
            mass_in_vol += dm;
            
            if (d->Gpot[kk1][jj1][ii1] > maxgpot_in_vol) maxgpot_in_vol = d->Gpot[kk1][jj1][ii1];
            
            dVol += grd->dV[kk1][jj1][ii1];
          }
        }
      }
    }
    
    //etherm_in_vol = etherm_in_vol;
    vxcm_in_vol = vxcm_in_vol/mass_in_vol;
    vycm_in_vol = vycm_in_vol/mass_in_vol;
    vzcm_in_vol = vzcm_in_vol/mass_in_vol;
    //mass_in_vol = mass_in_vol*dVol;
    
    ekin_in_vol          = 0.0;
    egravdeltapot_in_vol = 0.0;
    emag_in_vol = 0.0;
    
    for (k1 = -check_radius; k1 <= check_radius; k1++){
      for (j1 = -check_radius; j1 <= check_radius; j1++){
        for (i1 = -check_radius; i1 <= check_radius; i1++){
          if ((i1*i1 + j1*j1 + k1*k1) <= check_radius_sqr){
          
            ii1 = i1 + i;
            jj1 = j1 + j;
            kk1 = k1 + k;
            
            dens_loc = d->Vc[RHO][kk1][jj1][ii1];
            dm = dens_loc*dvol[kk1][jj1][ii1];
            
            ekin_in_vol += dm*(POW2(d->Vc[VX1][kk1][jj1][ii1] - vxcm_in_vol) + 
                               POW2(d->Vc[VX2][kk1][jj1][ii1] - vycm_in_vol) +
                               POW2(d->Vc[VX3][kk1][jj1][ii1] - vzcm_in_vol));
            
            egravdeltapot_in_vol += REDUCED_G*(d->Gpot[kk1][jj1][ii1] - maxgpot_in_vol)*dm;
            
            /* magnetic energy */
            #if PHYSICS == MHD
            emag_in_vol += 0.5*(POW2(d->Vc[BX1][kk1][jj1][ii1]) +
                                POW2(d->Vc[BX2][kk1][jj1][ii1]) +
                                POW2(d->Vc[BX3][kk1][jj1][ii1]))*dvol[kk1][jj1][ii1];
            #endif                        

          }
        }
      }
    }
    
    ekin_in_vol          = 0.5*ekin_in_vol;
    egravdeltapot_in_vol = - egravdeltapot_in_vol;
    //emag_in_vol          = (1./(8.*CONST_PI))*emag_in_vol*dVol;

    /* Jeans mass virial argument */
    #if (SINK_CHECK_JEANS_VIRIAL)
    if (2.0*etherm_in_vol > egravdeltapot_in_vol) create_sink = NO;
    #endif
    if (create_sink == NO) continue;
    
    /* Negative total energy */
    #if (SINK_CHECK_NEGATIVE_ENERGY)
    if ((etherm_in_vol + ekin_in_vol + emag_in_vol) > egravdeltapot_in_vol) create_sink = NO;
    #endif
    #endif

    if (create_sink == NO) continue;
    /* Finally create a particle if all the conditions are satisfied */
    
    newP.coord[IDIR] = grd->x[IDIR][i];
    newP.coord[JDIR] = grd->x[JDIR][j];
    newP.coord[KDIR] = grd->x[KDIR][k];

    newP.speed[IDIR] = 0.0;
    newP.speed[JDIR] = 0.0;
    newP.speed[KDIR] = 0.0;
    
    newP.angmom[IDIR] = 0.0;
    newP.angmom[JDIR] = 0.0;
    newP.angmom[KDIR] = 0.0;

    newP.mass  = 0.0;
    newP.mdot  = 0.0;
    newP.color = 0.0;
    newP.cell[IDIR] = i;
    newP.cell[JDIR] = j;
    newP.cell[KDIR] = k;
    newP.tinj       = g_time;
    
    Particles_Set_GlobalIndex(&newP, grd);
    
    status = Particles_Insert(&newP, d, PARTICLES_CREATE, grd);
    if (!status){
      printf("SinkCreateAccreate(): Particles_Inject(): error\n");
      QUIT_PLUTO(1);
    }else{
      printf("Sink particles has been created at step: %ld, intStage: %d, t = %.5e, x = %10.4lf, y = %10.4lf, z = %10.4lf, \
              id = %*d, rank = %*d.\n",g_stepNumber,g_intStage,g_time,newP.coord[IDIR],newP.coord[JDIR],newP.coord[KDIR],8,newP.id,4,prank);
      print("Sink particles has been created at step: %ld, intStage: %d, t = %.5e, x = %10.4lf, y = %10.4lf, z = %10.4lf, \
             id = %*d, rank = %*d.\n",g_stepNumber,g_intStage,g_time,newP.coord[IDIR],newP.coord[JDIR],newP.coord[KDIR],8,newP.id,4,prank);
    }
  }
  /* sync all the processor */
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  
  /* set ids for each particles that has been created */
  Particles_SetID(d->PHead);
  /* ======================= creation ends here ===================== */
  
  /* Merge newly created zero-mass particles if there is a symmetry in the problem
     Happens very rarely */
  #if (SINK_SYMMETRIC_MERGE)   
  SinkSymmetricMerging(d, grd, min_cell_length);
  #endif
  /* Free previous global particles list */
  FreeArray1D((void *) allP);
  
  /* Gather again */

  Particles_Boundary(d, grd);
  Particles_BoundaryExchange(d,grd);

}

/* ********************************************************************* */
void SinkAccrete(Data *d, Grid *grd)
/*!
 *********************************************************************** */
{
  int          i, j, k, dir, np;
  Particle     *allP, *p, *p_loc;
  double       dx, dy, dz;
  double       xcm, ycm, zcm, vxcm, vycm, vzcm, mass, mass_add;
  double       rad, dens, pres, cs2, dens_thresh, dens_thresh_factor, gamma;
  particleNode *currNode;
  RBox         box;
  double       r_acc, min_cell_length = 1.e99;
  long int     np_glob;
  
  static double *v;
  if (v==NULL) v = ARRAY_1D(NVAR, double);

  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_acc = SINK_ACCRETION_RADIUS*min_cell_length;

  /* Find density threshold pre-factor */  
  dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*POW2(r_acc));
  
    
  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  if (prank==0){
    #if PARTICLES_SINK_SUBCYCLE
      printf("         Total number of sink particles: %ld\n",np_glob);
      print("         Total number of sink particles: %ld\n",np_glob);
    #else
      if (g_intStage == 0){
        printf("         Total number of sink particles: %ld\n",np_glob);
        print("         Total number of sink particles: %ld\n",np_glob);
      }
    #endif
  }
  /* ========== start accretion loop ================== */
  
  double egrav_gas, egrav_part, egrav, ekin, vrad, etot;
  double dvx, dvy, dvz;
  double inner_r_accr, etot_min_inner_accr, etot_min;
  double ang_x, ang_y, ang_z, x_old, y_old, z_old;
  double prs_old;


  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  
  ConsToPrim3D (d->Uc, d->Vc, d->flag, &box, grd);

  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    
    /* contibution to the centre of mass calculation from the selected particle */
    
    xcm       = 0.0;
    ycm       = 0.0;
    zcm       = 0.0;
    
    vxcm      = 0.0;
    vycm      = 0.0;
    vzcm      = 0.0;
    
    ang_x     = 0.0;
    ang_y     = 0.0;
    ang_z     = 0.0;
    
    mass_add  = 0.0;
    
    int ncell = 0;
    
    DOM_LOOP(k,j,i){
    
      dens = d->Vc[RHO][k][j][i];
    
      #if (EOS == IDEAL)
        cs2 = g_gamma*d->Vc[PRS][k][j][i]/dens;
      #elif (EOS == ISOTHERMAL)
        cs2 = POW2(g_isoSoundSpeed);
      #elif (EOS == POLYTROPIC)
        gamma = Gamma(dens);
        cs2 = gamma*d->Vc[PRS][k][j][i]/dens;
      #elif (EOS == PVTE_LAW)
        v[RHO] = d->Vc[RHO][k][j][i];
        v[PRS] = d->Vc[PRS][k][j][i];
        gamma = Gamma1(v);
        cs2 = gamma*(d->Vc[PRS][k][j][i]/dens);
      #else
        #error Sink particle module is not compartible with the selected EOS.
      #endif

      /* If not uniform cartesian geometry, the cell size varies with position.
         So, we have to calculate the r_acc for each cell as well as the density threshold */
      #if !UNIFORM_CARTESIAN_GRID
        min_cell_length = MIN(grd->dx[IDIR][i],
                          MIN(grd->dx[JDIR][j],
                              grd->dx[KDIR][k]));
        r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
        dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*POW2(r_acc));
      #endif
    
      dens_thresh = dens_thresh_factor*cs2;
      
      if (dens <= dens_thresh) continue;
      
      dx = grd->x[IDIR][i] - p->coord[IDIR];
      dy = grd->x[JDIR][j] - p->coord[JDIR];
      dz = grd->x[KDIR][k] - p->coord[KDIR];
      
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      rad = sqrt(dx*dx + dy*dy + dz*dz);
      
      if (rad <= r_acc){
        /* mass to be accreted */
        mass = (dens - dens_thresh)*grd->dV[k][j][i];
        
        dvx = d->Vc[VX1][k][j][i] - p->speed[IDIR];
        dvy = d->Vc[VX2][k][j][i] - p->speed[JDIR];
        dvz = d->Vc[VX3][k][j][i] - p->speed[KDIR];
        
        egrav_gas = -(2./3.)*REDUCED_G*CONST_PI*dens_thresh*(POW2(r_acc)-POW2(rad))*mass;
        
        if (rad>0.){
          egrav_part = -REDUCED_G*p->mass*mass*((1./rad) - (1./r_acc));
        }else{
          egrav_part = -1.e99;
        }
        
        egrav = egrav_gas + egrav_gas;
        ekin = 0.5*mass*(POW2(dvx) + POW2(dvy) +POW2(dvz));
        
        etot = egrav + ekin;
        
        if (rad>0.){
          vrad = (dx*dvx + dy*dvy + dz*dvz)/rad;
        }else{
          vrad = 0.;
        }
        
        inner_r_accr = MAX(0.2*r_acc,pow(grd->dV[k][j][i],-1./3.));
        
        if (rad < inner_r_accr){
          mass_add += mass;
          xcm += mass*dx;
          ycm += mass*dy;
          zcm += mass*dz;
          
          vxcm += mass*dvx;
          vycm += mass*dvy;
          vzcm += mass*dvz;
          
          ang_x += (dy*d->Vc[VX3][k][j][i] - dz*d->Vc[VX2][k][j][i])*mass;
          ang_y += (dz*d->Vc[VX1][k][j][i] - dx*d->Vc[VX3][k][j][i])*mass;
          ang_z += (dx*d->Vc[VX2][k][j][i] - dy*d->Vc[VX1][k][j][i])*mass;

          d->Vc[RHO][k][j][i] = dens_thresh;
          #if EOS != ISOTHERMAL
            prs_old = d->Vc[PRS][k][j][i];
            d->Vc[PRS][k][j][i] = (dens_thresh/dens)*prs_old;
          #endif
          
        }else{
          if ((etot < 0.) && (vrad < 0.)){
            mass_add += mass;
            xcm += mass*dx;
            ycm += mass*dy;
            zcm += mass*dz;
          
            vxcm += mass*dvx;
            vycm += mass*dvy;
            vzcm += mass*dvz;

            ang_x += (dy*d->Vc[VX3][k][j][i] - dz*d->Vc[VX2][k][j][i])*mass;
            ang_y += (dz*d->Vc[VX1][k][j][i] - dx*d->Vc[VX3][k][j][i])*mass;
            ang_z += (dx*d->Vc[VX2][k][j][i] - dy*d->Vc[VX1][k][j][i])*mass;

            d->Vc[RHO][k][j][i] = dens_thresh;
            #if EOS != ISOTHERMAL
              prs_old = d->Vc[PRS][k][j][i];
              d->Vc[PRS][k][j][i] = (dens_thresh/dens)*prs_old;
            #endif
              
          }
        }
        /* remove the mass from the cell */ 
      }
    }
    
    /* collect the values from all the processor from this particle
       if a cell inside r_acc belongs to other processor */
    
    #ifdef PARALLEL
      MPI_Allreduce(MPI_IN_PLACE, &mass_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &xcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ycm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &zcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vxcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vycm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vzcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_x, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_y, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_z, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); 
      MPI_Allreduce(MPI_IN_PLACE, &ncell, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);           
    #endif
    
    /* update particles position and velocity in the local list */
   
    currNode = d->PHead;
    PARTICLES_LOOP(currNode, d->PHead){
      p_loc = &(currNode->p);
      if (p_loc->id == p->id){
        p_loc->mdot = mass_add/g_dt;
        mass_add += p->mass;
        
        xcm  = xcm/mass_add;
        ycm  = ycm/mass_add;
        zcm  = zcm/mass_add;
        
        vxcm = vxcm/mass_add;
        vycm = vycm/mass_add;
        vzcm = vzcm/mass_add;
      
        p_loc->mass = mass_add;
      
        x_old = p_loc->coord[IDIR];
        y_old = p_loc->coord[JDIR];
        z_old = p_loc->coord[KDIR];
        
        /* update the old arrays */
        DIM_LOOP(dir){
          p_loc->coord_old[dir]  = p_loc->coord[dir];
          p_loc->speed_old[dir]  = p_loc->speed[dir];
          p_loc->angmom_old[dir] = p_loc->angmom[dir];
        }
        
        /* update positions of the particle */
        p_loc->coord[IDIR] += xcm;
        p_loc->coord[JDIR] += ycm;
        p_loc->coord[KDIR] += zcm;
        
        /* update velocity of the particle */
        p_loc->speed[IDIR] += vxcm;
        p_loc->speed[JDIR] += vycm;
        p_loc->speed[KDIR] += vzcm;
        
        /* update spin of the particle (not that it is not orbital angular momentum */
        p_loc->angmom[IDIR] += ang_x - p_loc->mass*((p_loc->coord[JDIR]-y_old)*p_loc->speed[KDIR] - (p_loc->coord[KDIR]-z_old)*p_loc->speed[JDIR]);
        p_loc->angmom[JDIR] += ang_y - p_loc->mass*((p_loc->coord[KDIR]-z_old)*p_loc->speed[IDIR] - (p_loc->coord[IDIR]-x_old)*p_loc->speed[KDIR]);
        p_loc->angmom[KDIR] += ang_z - p_loc->mass*((p_loc->coord[IDIR]-x_old)*p_loc->speed[JDIR] - (p_loc->coord[JDIR]-y_old)*p_loc->speed[IDIR]);
        
        Particles_LocateCell(p_loc->coord,p_loc->cell,grd);
        Particles_Set_GlobalIndex(p_loc, grd);
      }
    }

    #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
    #endif
  }
  Particles_Boundary(d, grd);
  Particles_BoundaryExchange(d,grd);
  /* ======== accretion loop end here =========== */  

  /* fix the conservative varibale array from the primitive values
     that have been modified inside the accretion loop */
  PrimToCons3D(d->Vc, d->Uc, &box, grd);
  Boundary(d, 0, grd);

  FreeArray1D((void *) allP);
}



void SinkSymmetricMerging(Data *d, Grid *grd, double min_cell_length)
{
  int          i, j, k, ip1, ip2;
  int          np, np_to_merge, np_merged, ip2index;
  double       dxp, dyp, dzp;
  int          n_delete, n_keep;
  int          *delete_id, *keep_id;
  double       *keep_posx, *keep_posy, *keep_posz;
  Particle     *allP, *p, *p1, *p2;
  double       search_radius, pdist;
  int          *pindex, *plistcount, *merged_list, **plist;
  int          merged_already, merged_with_itself, sink_merging_happened;
  double       merged_xpos, merged_ypos, merged_zpos;
  particleNode *curr, *next;
  long int     np_glob;
  
  
  /* Gather global particles info */
  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  delete_id   = ARRAY_1D(np_glob,int);
  keep_id     = ARRAY_1D(np_glob,int);
  pindex      = ARRAY_1D(np_glob,int);
  plistcount  = ARRAY_1D(np_glob,int);
  merged_list = ARRAY_1D(np_glob,int);
  
  keep_posx = ARRAY_1D(np_glob,double);
  keep_posy = ARRAY_1D(np_glob,double);
  keep_posz = ARRAY_1D(np_glob,double);
    
  plist = ARRAY_2D(np_glob,np_glob,int);
  
  for (i=0; i<np_glob; i++){
    delete_id[i] = 0;
    keep_id[i]   = 0;

    merged_list[i] = 0;
    
    keep_posx[i] = 0.0;
    keep_posy[i] = 0.0;
    keep_posz[i] = 0.0;
  }
  
  n_delete = 0;
  n_keep = 0;
  
  /* only the master proc do the merging */
  if (prank == 0){
  
    /* find all particles that were just created (zero mass). */
    np_to_merge = 0;
    for (np=0; np<np_glob; np++){
      p = &(allP[np]);
      if (p->mass <= 0){
        pindex[np_to_merge] = np;
        np_to_merge += 1;
      }
    }
  
    /* np_to_merge is the number of mass-less particles
       for each particle: compute the distance to all other particles (including itself) 
       for each particle fill a list of particle indexes that are inside the search radius;
       the search radius is set to 1.1*sqrt(3)*cellsize */
    
    search_radius = 1.1*sqrt(3.0)*min_cell_length;
    
    for (ip1 = 0; ip1<np_to_merge; ip1++){
      p1 = &(allP[pindex[ip1]]);
      
      ip2index = 0;
      for (ip2=0; ip2<np_to_merge; ip2++){
        p2 = &(allP[pindex[ip2]]);
        
        dxp = p2->coord[IDIR] - p1->coord[IDIR];
        dyp = p2->coord[JDIR] - p1->coord[JDIR];
        dzp = p2->coord[KDIR] - p1->coord[KDIR];
        
        #if SINK_BOUNDARY == PERIODIC
          CorrectForPeriodicBC(&dxp, &dyp, &dzp);
        #endif
        pdist = sqrt(dxp*dxp + dyp*dyp + dzp*dzp);
        
        if (pdist <= search_radius){
          plist[ip1][ip2index] = ip2;
          ip2index += 1;
          plistcount[ip1] = ip2index;
        }
      }
    }
    
    /* Sanity check */
    
    for (ip1=0; ip1<np_to_merge; ip1++){
      for (ip2=0; ip2<plistcount[ip1]; ip2++){
        if (plistcount[ip1] != plistcount[plist[ip1][ip2]]){
          printf("SinkSymmetricMerging() : error, newly formed particles have unexpected relative positions\n");
          QUIT_PLUTO(1);
        }
      }
    }
    
    /* Merge zero mass sink particles that are inside of the search radius of one another */
    np_merged = 0;
    
    for (ip1=0; ip1<np_to_merge; ip1++){
      p1 = &(allP[pindex[ip1]]);
      
      merged_already = NO;
      merged_with_itself = YES;
      
      for (i=0; i<np_merged; i++){
        if (ip1 == merged_list[i]) merged_already = YES;
      }
      
      if (!merged_already){
        merged_xpos = 0.0;
        merged_ypos = 0.0;
        merged_zpos = 0.0;
        
        for (ip2=0; ip2<plistcount[ip1]; ip2++){
          p2 = &(allP[pindex[plist[ip1][ip2]]]);
          
          dxp = p2->coord[IDIR] - p1->coord[IDIR];
          dyp = p2->coord[JDIR] - p1->coord[JDIR];
          dzp = p2->coord[KDIR] - p1->coord[KDIR];
          #if SINK_BOUNDARY == PERIODIC
            CorrectForPeriodicBC(&dxp, &dyp, &dzp);
          #endif
          
          merged_xpos += p1->coord[IDIR] + dxp;
          merged_ypos += p1->coord[JDIR] + dyp;
          merged_zpos += p1->coord[KDIR] + dzp;
          
          merged_list[np_merged] = plist[ip1][ip2];
          np_merged += 1;
          
          /* delete merged particles; only keep ip1 (to which we merge) */
          if (ip1 != plist[ip1][ip2]){
            delete_id[n_delete] = p2->id;
            n_delete += 1;
            
            sink_merging_happened = YES;
            merged_with_itself = NO;
          }
          
          /* move ip1 to the new position (remember that we just merge zero mass particles in
           this incredibly complicated subroutine, so that only the position has to be changed
           to conserve all relevant physical quantities) */
          
          if (!merged_with_itself){
            keep_id[n_keep] = p1->id;
            
            keep_posx[n_keep] = merged_xpos/(double) plistcount[ip1];
            keep_posy[n_keep] = merged_ypos/(double) plistcount[ip1];
            keep_posz[n_keep] = merged_zpos/(double) plistcount[ip1];
            
            n_keep += 1;
          }
        }
      }
    }
    if (np_to_merge != np_merged){
      printf("SinkSymmetricMerging() : error, something went wrong. Pray for God.\n");
      QUIT_PLUTO(1);
    }
  }else{
    sink_merging_happened = YES;
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &sink_merging_happened, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
  #endif
  
  if (sink_merging_happened){
    
    #ifdef PARALLEL
      MPI_Allreduce(MPI_IN_PLACE, &n_delete, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &n_keep, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, delete_id, np_glob, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, keep_id, np_glob, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, keep_posx, np_glob, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, keep_posy, np_glob, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, keep_posz, np_glob, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
    
    /* Keep the particles */
    for (j=0; j<n_keep; j++){
      curr = d->PHead;
      PARTICLES_LOOP(curr, d->PHead){
        p = &(curr->p);
       
        if (p->id == keep_id[j]){
          p->coord[IDIR] = keep_posx[j];
          p->coord[JDIR] = keep_posy[j];
          p->coord[KDIR] = keep_posz[j];
          
          Particles_LocateCell(p->coord,p->cell,grd);
        }
      }
    }
  
    /* Delete the particles in delete_id */
    for (j=0; j<n_delete; j++){
      curr = d->PHead;
      while (curr != NULL){
        p = &(curr->p);
        next = curr->next;
        
        if (p->id == delete_id[j]) Particles_Destroy(curr,d);
        curr = next;
      }
    }
  }
  Particles_Boundary(d, grd);
  Particles_BoundaryExchange(d,grd);

  
  FreeArray1D((void *) delete_id);
  FreeArray1D((void *) keep_id);
  FreeArray1D((void *) keep_posx);
  FreeArray1D((void *) keep_posy);
  FreeArray1D((void *) keep_posz);
  FreeArray1D((void *) plistcount);
  FreeArray1D((void *) pindex);
  FreeArray1D((void *) merged_list);
  FreeArray2D((void **) plist);
  FreeArray1D((void *) allP);

}



void SinkAccreteNU(Data *d, Grid *grd)
{
  int          i, j, k, dir, np, ic;
  Particle     *allP, *p, *p_loc;
  double       dx, dy, dz, dxc, dyc, dzc, drc;
  double       xcm, ycm, zcm, vxcm, vycm, vzcm, mass, mass_add;
  double       rad, dens, pres, cs2, dens_thresh, dens_thresh_factor, gamma, dens_new;
  particleNode *currNode;
  RBox         box;
  double       r_acc, min_cell_length = 1.e99;
  long int     np_glob;

  if (prank==0) printf("Entering accretion loop....\n");  

  static double *v;
  if (v==NULL) v = ARRAY_1D(NVAR, double);

  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grd->dl_min[dir]);
  r_acc = SINK_ACCRETION_RADIUS*min_cell_length;

  /* Find density threshold pre-factor */  
  dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*POW2(r_acc));
  
    
  allP = GatherAllParticles(d, grd);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  if (prank==0){
    #if PARTICLES_SINK_SUBCYCLE
      printf("         Total number of sink particles: %ld\n",np_glob);
      print("         Total number of sink particles: %ld\n",np_glob);
    #else
      if (g_intStage == 0){
        printf("         Total number of sink particles: %ld\n",np_glob);
        print("         Total number of sink particles: %ld\n",np_glob);
      }
    #endif
  }
  /* ========== start accretion loop ================== */
  
  double egrav_gas, egrav_part, egrav, ekin, vrad, etot;
  double dvx, dvy, dvz;
  double inner_r_accr, etot_min_inner_accr, etot_min;
  double ang_x, ang_y, ang_z, x_old, y_old, z_old;
  double prs_old;


  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  
  ConsToPrim3D (d->Uc, d->Vc, d->flag, &box, grd);

  double corners[3][8];
  
  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    
    /* contibution to the centre of mass calculation from the selected particle */
    
    xcm       = 0.0;
    ycm       = 0.0;
    zcm       = 0.0;
    
    vxcm      = 0.0;
    vycm      = 0.0;
    vzcm      = 0.0;
    
    ang_x     = 0.0;
    ang_y     = 0.0;
    ang_z     = 0.0;
    
    mass_add  = 0.0;
    
    int ncell = 0;
    double frac;
    DOM_LOOP(k,j,i){

      corners[0][0] = corners[0][3] = corners[0][4] = corners[0][7] = grd->xl[0][i];
      corners[0][1] = corners[0][2] = corners[0][5] = corners[0][6] = grd->xr[0][i];

      corners[1][0] = corners[1][1] = corners[1][4] = corners[1][5] = grd->xl[1][j];
      corners[1][2] = corners[1][3] = corners[1][6] = corners[1][7] = grd->xr[1][j];

      corners[2][0] = corners[2][1] = corners[2][2] = corners[2][3] = grd->xl[2][k];
      corners[2][4] = corners[2][5] = corners[2][6] = corners[2][7] = grd->xr[2][k];

      dens = d->Vc[RHO][k][j][i];
    
      #if (EOS == IDEAL)
        cs2 = g_gamma*d->Vc[PRS][k][j][i]/dens;
      #elif (EOS == ISOTHERMAL)
        cs2 = POW2(g_isoSoundSpeed);
      #elif (EOS == POLYTROPIC)
        gamma = Gamma(dens);
        cs2 = gamma*d->Vc[PRS][k][j][i]/dens;
      #elif (EOS == PVTE_LAW)
        v[RHO] = d->Vc[RHO][k][j][i];
        v[PRS] = d->Vc[PRS][k][j][i];
        gamma = Gamma1(v);
        cs2 = gamma*(d->Vc[PRS][k][j][i]/dens);
      #else
        #error Sink particle module is not compartible with the selected EOS.
      #endif
    
      dens_thresh = dens_thresh_factor*cs2;
      
      if (dens <= dens_thresh) continue;
      
      dx = grd->x[IDIR][i] - p->coord[IDIR];
      dy = grd->x[JDIR][j] - p->coord[JDIR];
      dz = grd->x[KDIR][k] - p->coord[KDIR];
      
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      rad = sqrt(dx*dx + dy*dy + dz*dz);

      frac = 0.;
      for (ic=0; ic<8; ic++){
        dxc = corners[IDIR][ic] - p->coord[IDIR];
        dyc = corners[JDIR][ic] - p->coord[JDIR];
        dzc = corners[KDIR][ic] - p->coord[KDIR];

        drc = sqrt(dxc*dxc + dyc*dyc + dzc*dzc);

        if (drc <= r_acc){
          frac += 1.;
        }
      }
      frac = frac/8.;
      
      if (rad <= r_acc || frac > 0.){
        //if (rad <= r_acc) frac = 1.;

        /* mass to be accreted */
        mass = frac*(dens - dens_thresh)*grd->dV[k][j][i];
        
        dvx = d->Vc[VX1][k][j][i] - p->speed[IDIR];
        dvy = d->Vc[VX2][k][j][i] - p->speed[JDIR];
        dvz = d->Vc[VX3][k][j][i] - p->speed[KDIR];
        
        egrav_gas = -(2./3.)*REDUCED_G*CONST_PI*dens_thresh*(POW2(r_acc)-POW2(rad))*mass;
        
        if (rad>0.){
          egrav_part = -REDUCED_G*p->mass*mass*((1./rad) - (1./r_acc));
        }else{
          egrav_part = -1.e99;
        }
        
        egrav = egrav_gas + egrav_gas;
        ekin = 0.5*mass*(POW2(dvx) + POW2(dvy) +POW2(dvz));
        
        etot = egrav + ekin;
        
        if (rad>0.){
          vrad = (dx*dvx + dy*dvy + dz*dvz)/rad;
        }else{
          vrad = 0.;
        }
        
        inner_r_accr = MAX(0.2*r_acc,pow(grd->dV[k][j][i],-1./3.));
        
        if (rad < inner_r_accr){
          mass_add += mass;
          xcm += mass*dx;
          ycm += mass*dy;
          zcm += mass*dz;
          
          vxcm += mass*dvx;
          vycm += mass*dvy;
          vzcm += mass*dvz;
          
          ang_x += (dy*d->Vc[VX3][k][j][i] - dz*d->Vc[VX2][k][j][i])*mass;
          ang_y += (dz*d->Vc[VX1][k][j][i] - dx*d->Vc[VX3][k][j][i])*mass;
          ang_z += (dx*d->Vc[VX2][k][j][i] - dy*d->Vc[VX1][k][j][i])*mass;
          
          dens_new = (1. - frac)*dens + frac*dens_thresh;
          d->Vc[RHO][k][j][i] = dens_new;
          #if EOS != ISOTHERMAL
            prs_old = d->Vc[PRS][k][j][i];
            d->Vc[PRS][k][j][i] = (dens_new/dens)*prs_old;
          #endif
          
        }else{
          if ((etot < 0.) && (vrad < 0.)){
            mass_add += mass;
            xcm += mass*dx;
            ycm += mass*dy;
            zcm += mass*dz;
          
            vxcm += mass*dvx;
            vycm += mass*dvy;
            vzcm += mass*dvz;

            ang_x += (dy*d->Vc[VX3][k][j][i] - dz*d->Vc[VX2][k][j][i])*mass;
            ang_y += (dz*d->Vc[VX1][k][j][i] - dx*d->Vc[VX3][k][j][i])*mass;
            ang_z += (dx*d->Vc[VX2][k][j][i] - dy*d->Vc[VX1][k][j][i])*mass;
          
            dens_new = (1. - frac)*dens + frac*dens_thresh;
            d->Vc[RHO][k][j][i] = dens_new;
            #if EOS != ISOTHERMAL
              prs_old = d->Vc[PRS][k][j][i];
              d->Vc[PRS][k][j][i] = (dens_new/dens)*prs_old;
            #endif
              
          }
        }
        /* remove the mass from the cell */ 
      }
    }
    
    /* collect the values from all the processor from this particle
       if a cell inside r_acc belongs to other processor */
    
    #ifdef PARALLEL
      MPI_Allreduce(MPI_IN_PLACE, &mass_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &xcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ycm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &zcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vxcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vycm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &vzcm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_x, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_y, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &ang_z, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); 
      MPI_Allreduce(MPI_IN_PLACE, &ncell, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);           
    #endif
    
    /* update particles position and velocity in the local list */
   
    currNode = d->PHead;
    PARTICLES_LOOP(currNode, d->PHead){
      p_loc = &(currNode->p);
      if (p_loc->id == p->id){
        p_loc->mdot = mass_add/g_dt;
        mass_add += p->mass;
        
        xcm  = xcm/mass_add;
        ycm  = ycm/mass_add;
        zcm  = zcm/mass_add;
        
        vxcm = vxcm/mass_add;
        vycm = vycm/mass_add;
        vzcm = vzcm/mass_add;
      
        p_loc->mass = mass_add;
      
        x_old = p_loc->coord[IDIR];
        y_old = p_loc->coord[JDIR];
        z_old = p_loc->coord[KDIR];
        
        /* update the old arrays */
        DIM_LOOP(dir){
          p_loc->coord_old[dir]  = p_loc->coord[dir];
          p_loc->speed_old[dir]  = p_loc->speed[dir];
          p_loc->angmom_old[dir] = p_loc->angmom[dir];
        }
        
        /* update positions of the particle */
        p_loc->coord[IDIR] += xcm;
        p_loc->coord[JDIR] += ycm;
        p_loc->coord[KDIR] += zcm;
        
        /* update velocity of the particle */
        p_loc->speed[IDIR] += vxcm;
        p_loc->speed[JDIR] += vycm;
        p_loc->speed[KDIR] += vzcm;
        
        /* update spin of the particle (not that it is not orbital angular momentum */
        p_loc->angmom[IDIR] += ang_x - p_loc->mass*((p_loc->coord[JDIR]-y_old)*p_loc->speed[KDIR] - (p_loc->coord[KDIR]-z_old)*p_loc->speed[JDIR]);
        p_loc->angmom[JDIR] += ang_y - p_loc->mass*((p_loc->coord[KDIR]-z_old)*p_loc->speed[IDIR] - (p_loc->coord[IDIR]-x_old)*p_loc->speed[KDIR]);
        p_loc->angmom[KDIR] += ang_z - p_loc->mass*((p_loc->coord[IDIR]-x_old)*p_loc->speed[JDIR] - (p_loc->coord[JDIR]-y_old)*p_loc->speed[IDIR]);
        
        Particles_LocateCell(p_loc->coord,p_loc->cell,grd);
        Particles_Set_GlobalIndex(p_loc, grd);
      }
    }

    #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
    #endif
  }
  Particles_Boundary(d, grd);
  Particles_BoundaryExchange(d,grd);
  /* ======== accretion loop end here =========== */  

  /* fix the conservative varibale array from the primitive values
     that have been modified inside the accretion loop */
  PrimToCons3D(d->Vc, d->Uc, &box, grd);
  Boundary(d, 0, grd);
  
  FreeArray1D((void *) allP);
}

















