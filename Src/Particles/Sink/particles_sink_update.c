/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \brief Advance sink particles using a (subcycled) Kick-Drift-Kick
 *        leap-frog integrator and handle all associated sink–gas,
 *        sink–sink, and external-force couplings.
 *
 * This file contains the main sink particle evolution routine of PLUTO.
 * It performs time integration of sink particle trajectories using a
 * second-order Leap-Frog scheme (KDK formulation), optionally combined
 * with subcycling to ensure accuracy in highly dynamical gravitational
 * environments.
 *
 * The particle update includes:
 *
 *  - Sink–sink (N-body) gravitational interactions
 *  - Gas–sink gravitational coupling
 *  - External body forces (central or user-defined potentials/fields)
 *  - Sink creation, accretion, merging, and outflow (if enabled)
 *  - Optional self-gravity updates via Poisson solve after mass changes
 *
 * The integration is performed in Cartesian coordinates regardless of
 * the native simulation geometry. For curvilinear geometries, particle
 * positions and velocities are transformed into Cartesian space before
 * force evaluation and integration, and then transformed back to the
 * chosen coordinate system. This approach ensures a consistent and
 * geometrically simple formulation of the equations of motion.
 *
 * In subcycling mode, the particle system is advanced using multiple
 * internal timesteps determined dynamically from gravitational and
 * velocity constraints:
 *
 * \f[
 *   \Delta t_{\mathrm{sub}} = \min \left(
 *     \sqrt{\frac{r_{\min}}{a_{\max}}},\;
 *     \frac{\Delta x_{\min}}{v_{\max}}
 *   \right)
 * \f]
 *
 * where \f$r_{\min}\f$ is the minimum particle separation, \f$a_{\max}\f$
 * is the maximum acceleration, and \f$\Delta x_{\min}\f$ is the local
 * resolution scale.
 *
 * The routine also ensures MPI consistency by exchanging particle data
 * across domain boundaries and reducing timestep constraints globally.
 *
 * After each full update, particle cell indices are recomputed and
 * optional sink operations (creation, accretion, merging, and outflow)
 * are applied. If required, the gravitational potential is recomputed
 * to reflect updated mass distributions.
 *
 * Finally, a particle timestep constraint based on local velocity and
 * grid spacing is computed and stored in the particle time-step structure.
 *
 * \authors  A. Mandal (amandal@aip.de)
 *
 * \date    Apr 15, 2025
 *
 * \note Subcycling can be disabled, in which case a single Leap-Frog
 *       step is performed per hydro timestep.
 *
 * \note All force evaluations are performed in Cartesian coordinates
 *       for consistency and simplicity.
 *
 * \attention This is the central driver routine for sink particle
 *            evolution and is computationally expensive due to repeated
 *            global particle loops and force evaluations.
 */
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Particles_Sink_Update(Data *d, timeStep *Dts, double dt, Grid *grid)
/*!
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
  static int    first_call = 1;
  
#if SHOW_TIMING
  clock_t clock_beg = clock();
#endif

  if (first_call){
    PARTICLES_LOOP(curNode,d->PHead){
      p = &(curNode->p);
      Particles_LocateCell(p->coord,p->cell,grid);

      TO_CART_COORD(p->coord[0], p->coord[1], p->coord[2],
                    p->coord_cart[0], p->coord_cart[1], p->coord_cart[2]);
    }
    first_call = 0;
  }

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
          p->acc[dir]     = 0.0;
          p->acc_ind[dir] = 0.0;
        }
      }

      SinkAddDirectForces(d, grid, w);

      #if INDIRECT_TERMS
        AddIndirectForcesOnSink(d, grid);
      #endif

      dt_sub = SinkGetSubcycleDt(d,grid);
    
      if (t_sub + dt_sub >= dt){
        dt_sub = dt - t_sub;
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
            vp[dir]          += dt_sub*(p->acc[dir] + p->acc_ind[dir])/2.0;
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
          p->acc[dir]     = 0.0;
          p->acc_ind[dir] = 0.0;
        }
      }
    
      SinkAddDirectForces(d, grid, w);

      #if INDIRECT_TERMS
        AddIndirectForcesOnSink(d, grid);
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
            vp[dir] += dt_sub*(p->acc[dir] + p->acc_ind[dir])/2.0;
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
        p->acc[dir]     = 0.0;
        p->acc_ind[dir] = 0.0;
      }
    }

    SinkAddDirectForces(d, grid, w);

    #if INDIRECT_TERMS
      AddIndirectForcesOnSink(d, grid);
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
          vp[dir]          += dt*(p->acc[dir] + p->acc_ind[dir])/2.0;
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

    SinkAddDirectForces(d, grid, w);

    #if INDIRECT_TERMS
      AddIndirectForcesOnSink(d, grid);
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
          vp[dir]           += dt*(p->acc[dir] + p->acc_ind[dir])/2.0;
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
    SinkOutflow(d, Dts, grid);
  #endif
  
  // If sink to gas force is enabled calculate
  // the sink to gas acceleration.
  #if (SINK_TO_GAS_FORCE)
  CalculateSinkToGasAcceleration(d, grid);
  #endif

  // If sink to gas indirect term is activated, 
  // calculate the acceleration, after the final coordinate update
  #if INDIRECT_TERMS && INDIRECT_SINK_TO_GAS
  CalculateSinkIndirectTerm(d, grid);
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

