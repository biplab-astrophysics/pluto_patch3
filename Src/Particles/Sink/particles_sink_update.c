/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Advance the sink particles using subcycle.
        Leap-Frog integrator is used.

 \authors  A. Mandal
 
 \date    Aug 13, 2023
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_Sink_Update(Data *d, timeStep *Dts, double dt, Grid *grid)
/*!
 *
 * \param [in]   d      Pointer to PLUTO data structure.
 * \param [in]   dt     Time step dt.
 * \param [in]   grid   Pointer to the PLUTO grid structure.
 *********************************************************************** */
{
  int           dir;
  double        inv_dt, scrh;
  static double ***w;
  particleNode  *curNode;
  Particle      *p;
  double        r_soft, min_cell_length = 1e99;
  double        dt_sub, t_sub;
  int           ncycle, stop_subcycle = NO;
  long int      nparticles_glob;
  int           uniform;
  
#if SHOW_TIMING
  clock_t clock_beg = clock();
#endif

  uniform = 1;
  DIM_LOOP(dir){
    if (grid->uniform[dir] == 1){
      uniform *= 1;
    }else{
      uniform *= 0;
    }
  }
  
  inv_dt = 1.e-18;
  DIM_LOOP(dir) min_cell_length = MIN(grid->dl_min[dir],min_cell_length);
  r_soft = SINK_SOFTENING_RADIUS*min_cell_length;

  if (w == NULL) w = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
  
  t_sub = 0.0;
  ncycle = 0;
  
  #if PARTICLES_SINK_SUBCYCLE == YES
    
    while (!stop_subcycle){
      PARTICLES_LOOP(curNode,d->PHead){
        p = &(curNode->p);
        DIM_LOOP(dir){
          p->acc_old[dir] = p->acc[dir];
          p->acc[dir] = 0.0;
        }
      }
        
      #if (ACTIVE_SINK)
        #if (NBODY_FORCE)
          CalculateNBodyAcceleration(d, grid);
        #endif
      
        #if (GAS_TO_SINK_FORCE)
          CalculateGasToSinkAcceleration(d, grid, w);
        #endif
      
        #if (SINK_BODY_FORCE)
          CalculateCentralAcceleration(d, grid);
        #endif
      #endif
    
      dt_sub = SinkGetSubcycleDt(d,grid);
    
      if (t_sub + dt_sub >= dt){
        dt_sub = g_dt - t_sub;
        stop_subcycle = YES;
      }

      // first stage of the leapfrog integrator 
      curNode = d->PHead;
      PARTICLES_LOOP(curNode, d->PHead){
        p   = &(curNode->p);
        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir] = p->speed[dir];
          p->speed[dir] += dt_sub*p->acc[dir]/2.0;
          
          // drift 
          p->coord_old[dir] = p->coord[dir];
          p->coord[dir] += dt_sub*p->speed[dir];
        }
      } // end of the first stage of the leapfrog
    
      Particles_Boundary(d, grid);
      Particles_BoundaryExchange(d, grid);
    
      PARTICLES_LOOP(curNode,d->PHead){
        p = &(curNode->p);
        DIM_LOOP(dir){
          p->acc_old[dir] = p->acc[dir];
          p->acc[dir] = 0.0;
        }
      }
    
      #if (ACTIVE_SINK)
        #if (NBODY_FORCE)
          CalculateNBodyAcceleration(d, grid);
        #endif
      
        #if (GAS_TO_SINK_FORCE)
          CalculateGasToSinkAcceleration(d, grid, w);
        #endif
      
        #if (SINK_BODY_FORCE)
          CalculateCentralAcceleration(d, grid);
        #endif
      #endif

      // second stage of the leapfrog integrator 
      curNode = d->PHead;
      PARTICLES_LOOP(curNode, d->PHead){
        p = &(curNode->p);

          DIM_LOOP(dir){
            // kick 
            p->speed_old[dir] = p->speed[dir];
            p->speed[dir] += dt_sub*p->acc[dir]/2.0;
          }
      } //end of the second stage of the leapfrog
      
      t_sub += dt_sub;
      ncycle++;
    }
    
    print("         Number of subcycle: %d\n",ncycle);
    if (prank==0) printf("         Number of subcycle: %d\n",ncycle);
  #else // if subcycle is not enabled

    PARTICLES_LOOP(curNode,d->PHead){
      p = &(curNode->p);
      DIM_LOOP(dir){
        p->acc_old[dir] = p->acc[dir];
        p->acc[dir] = 0.0;
      }
    }
  
      
    #if (ACTIVE_SINK)
      #if (NBODY_FORCE)
        CalculateNBodyAcceleration(d, grid);
      #endif
      
      #if (GAS_TO_SINK_FORCE)
        CalculateGasToSinkAcceleration(d, grid, w);
      #endif
      
      #if (SINK_BODY_FORCE)
        CalculateCentralAcceleration(d, grid);
      #endif

    #endif
    
    // first stage of the leapfrog integrator 
    curNode = d->PHead;
    PARTICLES_LOOP(curNode, d->PHead){
      p   = &(curNode->p);
      DIM_LOOP(dir){
          // kick 
          p->speed_old[dir] = p->speed[dir];
          p->speed[dir] += g_dt*p->acc[dir]/2.0;
          
          // drift 
          p->coord_old[dir] = p->coord[dir];
          p->coord[dir] += g_dt*p->speed[dir];
        }
    } // end of the first stage of the leapfrog
    
    Particles_Boundary(d, grid);
    Particles_BoundaryExchange(d, grid);
    
    
    // reset the acceleration for the next kick calculation
    PARTICLES_LOOP(curNode,d->PHead){
      p = &(curNode->p);
      DIM_LOOP(dir){
        p->acc_old[dir] = p->acc[dir];
        p->acc[dir] = 0.0;
      }
    }
    
    #if (ACTIVE_SINK)
      #if (NBODY_FORCE)
        CalculateNBodyAcceleration(d, grid);
      #endif
  
      #if (GAS_TO_SINK_FORCE)
        CalculateGasToSinkAcceleration(d, grid, w);
      #endif
      
      #if (SINK_BODY_FORCE)
        CalculateCentralAcceleration(d, grid);
      #endif
    #endif

    // second stage of the leapfrog integrator 
    curNode = d->PHead;
    PARTICLES_LOOP(curNode, d->PHead){
      p = &(curNode->p);

        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir] = p->speed[dir];
          p->speed[dir] += g_dt*p->acc[dir]/2.0;
        }
    } //end of the second stage of the leapfrog 
  #endif

  // update the boundary after the evolution stage
  Particles_Boundary(d, grid);
  Particles_BoundaryExchange(d, grid);
  
  // Update the cell information of the particles
  PARTICLES_LOOP(curNode, d->PHead){
    p = &(curNode->p);
    Particles_LocateCell(p->coord,p->cell,grid);
  }

  // Now create sink and add gas to the sinks
  #if ACTIVE_SINK
    #if SINK_TYPE == STAR
      #if SINK_CREATE
        SinkCreate(d,grid);
      #endif
      
      #if SINK_ACCRETION
        if (uniform){
          SinkAccrete(d, grid);
        }else{
          SinkAccrete(d, grid);
        }
      #endif
    #elif SINK_TYPE == CLUSTER
      if (g_time >= g_sinkFormStartTime){
        ClusterCreateAddGas(d, grid);
      }
      
    #endif
  
    // if sink merging is needed 
    #if ((SINK_TYPE == STAR) && (SINK_MERGING == YES))
      SinkMerge(d, grid);
    #endif
    
    #if (SINK_OUTFLOW)
    SinkOutflow(d, grid);
    #endif
  #endif
  
  // If sink to gas force is enabled calculate
  // the sink to gas acceleration.
  #if (ACTIVE_SINK && SINK_TO_GAS_FORCE)
  CalculateSinkToGasAcceleration(d, grid);
  #endif

  // Global number of particles
  nparticles_glob = p_nparticles;
  #ifdef PARALLEL
  MPI_Allreduce(&p_nparticles,&nparticles_glob,1,MPI_LONG,MPI_SUM,MPI_COMM_WORLD);
  #endif  
  
  //Solve poisson equation after creation as the density structure has changed (if needed).
  #if SOLVE_AFTER_CREATION
    if (nparticles_glob > 0){
      #if GRAV_SOLVER == MULTIGRID
        MultigridSolver(d->Vc[RHO], d->Gpot, grid, g_mg_levels, g_mg_nlevel, g_poisson_tol);
      #else
        SingleGridSolver(d->Vc[RHO], d->Gpot, grid, g_sg_grid, g_poisson_tol);
      #endif
    
      #if (SELF_GRAV || GAS_TO_SINK_FORCE)
        CalculateGravAcceleration(d, grid);
      #endif
    }
  #endif
  
  
  /* calculate particle timestep based on velocity */
  double vmag;
  double min_dx;
  curNode = d->PHead;
  PARTICLES_LOOP(curNode,d->PHead){
    p = &(curNode->p);
    
    vmag = DIM_EXPAND(POW2(p->speed[0]), +POW2(p->speed[1]), +POW2(p->speed[2]));
    vmag = sqrt(vmag);
    
    min_dx = 1e99;
    DIM_LOOP(dir) min_dx = MIN(min_dx,grid->dx[dir][p->cell[dir]]);
    
    scrh = vmag/(PARTICLES_SINK_NCELL_MAX*min_dx);
    inv_dt = MAX(inv_dt,scrh);
  }
  Dts->invDt_particles = inv_dt;

#if SHOW_TIMING
  Dts->clock_particles = (double)(clock() - clock_beg)/CLOCKS_PER_SEC;
#endif
  
}

