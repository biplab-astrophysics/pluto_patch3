/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Advance the sink particles using subcycle.
        Leap-Frog integrator is used.

 \authors  A. Mandal (amandal@aip.de)
 
 \date    Apr 15, 2025
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_Sink_Update(Data *d, timeStep *Dts, double dt, Grid *grid)
/*!
 * Update the sink particles orbit using a variable timestep Leap-frog
 * integrator using Kick-drift-kick (KDK) scheme.
 *
 * NOTE: Irrespective of the chosen geometry, the integration is done in
 * Cartesian geometry. For non-Cartesian geometry, velocity and position
 * are first transformed into Cartesian system. The forces are also
 * computed in Cartesian system. After the completion of the integration
 * the positions and velocities of each particle are transformed back to
 * the chosen geometry. This is done due to the simplicity equation of 
 * the equation of motion as well as the components of forces in the
 * Cartesian coordinate system.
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
  double        dt_sub, t_sub;
  int           ncycle, stop_subcycle = NO;
  long int      nparticles_glob;
  int           uniform;
  double        xp[3], vp[3];
  int           ip, jp, kp;
  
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
        
        #if GEOMETRY == CARTESIAN
          DIM_LOOP(dir){
            // kick 
            p->speed_old[dir] = p->speed[dir];
            p->speed[dir]    += dt_sub*p->acc[dir]/2.0;
          
            // drift 
            p->coord_old[dir]  = p->coord[dir];
            p->coord[dir]     += dt_sub*p->speed[dir];
            p->coord_cart[dir] = p->coord[dir];
          }
        
        #else
          //Here we move to Cartesian coordinate
          // Transform the coordinate
          TO_CART_COORD(p->coord[0], p->coord[1], p->coord[2],
                        xp[0], xp[1], xp[2]);
          // Transform the velocities
          ConvertVelocityToCartesian(p->speed[0], p->speed[1], p->speed[2],
                                     p->coord[0], p->coord[1], p->coord[2],
                                     &vp[0], &vp[1], &vp[2]);
          DIM_LOOP(dir){
            // kick 
            p->speed_old[dir] = p->speed[dir];
            vp[dir]          += dt_sub*p->acc[dir]/2.0;
            p->speed[dir]     = vp[dir];
          
            // drift 
            p->coord_old[dir]  = p->coord[dir];
            xp[dir]           += dt_sub*vp[dir];
            p->coord_cart[dir] = xp[dir];
          }
          // The coordinate update is done.
          // Transform back to the chosen geometry
          FROM_CART_COORD(xp[IDIR], xp[JDIR], xp[KDIR],
                          p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif
      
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

        #if GEOMETRY == CARTESIAN
          DIM_LOOP(dir){
            // kick 
            p->speed_old[dir]  = p->speed[dir];
            p->speed[dir]     += dt_sub*p->acc[dir]/2.0;
            p->speed_cart[dir] = p->speed[dir];
          }
        #else
          DIM_LOOP(dir){
            // kick 
            p->speed_old[dir] = vp[dir] = p->speed[dir];
            vp[dir] += dt_sub*p->acc[dir]/2.0;
            p->speed_cart[dir] = vp[dir];
          }
          // Now transform back the velocity
          ConvertVelocityFromCartesian(vp[IDIR], vp[JDIR], vp[KDIR],
                                       p->coord[IDIR], p->coord[JDIR], p->coord[KDIR],
                                       &(p->speed[IDIR]), &(p->speed[JDIR]), &(p->speed[KDIR]));
      #endif
      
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
      
      #if GEOMETRY == CARTESIAN
        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir] = p->speed[dir];
          p->speed[dir]    += dt*p->acc[dir]/2.0;
          
          // drift 
          p->coord_old[dir]  = p->coord[dir];
          p->coord[dir]     += dt*p->speed[dir];
          p->coord_cart[dir] = p->coord[dir];
        }      
      #else
        //Here we move to Cartesian coordinate
        // Transform the coordinate
        TO_CART_COORD(p->coord[0], p->coord[1], p->coord[2],
                      xp[0], xp[1], xp[2]);              
        // Transform the velocities
        ConvertVelocityToCartesian(p->speed[0], p->speed[1], p->speed[2],
                                   p->coord[0], p->coord[1], p->coord[2],
                                   &vp[0], &vp[1], &vp[2]);
        
        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir] = p->speed[dir];
          vp[dir]          += dt*p->acc[dir]/2.0;
          p->speed[dir]     = vp[dir];
          
          // drift 
          p->coord_old[dir]  = p->coord[dir];
          xp[dir]           += dt*vp[dir];
          p->coord_cart[dir] = xp[dir];
        }
        
        // The coordinate update is done.
        // Transform back to the chosen geometry
        FROM_CART_COORD(xp[IDIR], xp[JDIR], xp[KDIR],
                        p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
      #endif
      Particles_LocateCell(p->coord,p->cell,grid);
      
    }// end of the first stage of the leapfrog
    
    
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
      #if GEOMETRY == CARTESIAN
        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir]  = p->speed[dir];
          p->speed[dir]     += dt*p->acc[dir]/2.0;
          p->speed_cart[dir] = p->speed[dir];
        }      
      #else
        DIM_LOOP(dir){
          // kick 
          p->speed_old[dir]  = vp[dir] = p->speed[dir];
          vp[dir]           += dt*p->acc[dir]/2.0;
          p->speed_cart[dir] = vp[dir];
        }

        // Now transform back the velocity
        ConvertVelocityFromCartesian(vp[IDIR], vp[JDIR], vp[KDIR],
                                     p->coord[IDIR], p->coord[JDIR], p->coord[KDIR],
                                     &(p->speed[IDIR]), &(p->speed[JDIR]), &(p->speed[KDIR]));
      #endif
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
        #if GEOMETRY != CARTESIAN
          #error SinkCreate() only works in Cartesian geometry currently.
        #endif
        SinkCreate(d,grid);
      #endif
      
      #if SINK_ACCRETION
        #if GEOMETRY != CARTESIAN
          #error SinkAccrete() only works in Cartesian geometry currently.
        #endif      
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
  
  // calculate particle timestep based on velocity
  double vmag;
  double dx, min_dx;
  curNode = d->PHead;
  PARTICLES_LOOP(curNode,d->PHead){
    p = &(curNode->p);
    
    ip = p->cell[IDIR];
    jp = p->cell[JDIR];
    kp = p->cell[KDIR];

    #if !UNIFORM_CARTESIAN_GRID    
    vmag = DIM_EXPAND(POW2(p->speed_cart[0]), 
                     +POW2(p->speed_cart[1]), 
                     +POW2(p->speed_cart[2]));
    

    min_dx = MIN(Length_1(ip, jp, kp, grid),
             MIN(Length_2(ip, jp, kp, grid),
                 Length_3(ip, jp, kp, grid)));
    #else
    vmag = DIM_EXPAND(POW2(p->speed[0]), 
                     +POW2(p->speed[1]), 
                     +POW2(p->speed[2]));

    min_dx = MIN(grid->dl_min[IDIR],
             MIN(grid->dl_min[JDIR],
                 grid->dl_min[KDIR]));
    #endif

    vmag = sqrt(vmag);
    
    scrh = vmag/(PARTICLES_SINK_NCELL_MAX*min_dx);
    inv_dt = MAX(inv_dt,scrh);
  }
  Dts->invDt_particles = inv_dt;
  
#if SHOW_TIMING
  Dts->clock_particles = (double)(clock() - clock_beg)/CLOCKS_PER_SEC;
#endif
  
}

