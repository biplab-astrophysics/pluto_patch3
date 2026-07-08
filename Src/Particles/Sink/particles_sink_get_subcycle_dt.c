/* /////////////////////////////////////////////// */
/*!
 * \brief   Compute the adaptive subcycling timestep for sink particles
 *
 * This file contains a single routine that determines the appropriate
 * time step for the integration of sink particle dynamics in PLUTO.
 *
 * The timestep is computed based on multiple dynamical constraints:
 *
 *  - Local gravitational acceleration of sink particles
 *  - Relative distances between sink particles
 *  - Maximum particle velocities (in Cartesian or curvilinear geometry)
 *  - Local grid resolution constraints in physical space
 *
 * The method combines these constraints to enforce a stable integration
 * of particle orbits and sink–sink interactions. In particular, the
 * timestep is limited by:
 *
 * \f[
 *   \Delta t \le C \min \left(
 *     \sqrt{\frac{r_{\min}}{a_{\max}}},\;
 *     \frac{\Delta x_{\min}}{v_{\max}}
 *   \right)
 * \f]
 *
 * where \f$r_{\min}\f$ is the minimum particle separation, \f$a_{\max}\f$
 * is the maximum particle acceleration, and \f$\Delta x_{\min}\f$ is the
 * smallest relevant spatial resolution scale in physical coordinates.
 *
 * Periodic boundary conditions are accounted for when computing particle
 * separations using the minimum-image convention. In non-Cartesian
 * geometries, coordinates are first transformed into Cartesian space
 * before distance evaluation.
 *
 * The resulting timestep is globally reduced across MPI ranks to ensure
 * consistency in parallel simulations.
 *
 * \author  A. Mandal (amandal@aip.de)
 * \date    July 25, 2023
 *
 * \note This routine performs an all-to-all particle distance evaluation
 *       and may become expensive for large particle numbers.
 *
 * \attention The returned timestep is intended for subcycling sink
 *            particle integration and is not necessarily tied to the
 *            MHD hydrodynamic timestep.
 */
/* /////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
double SinkGetSubcycleDt(Data *d, Grid *grid)
/*!
 * \param [in,out] d      pointer to Data structure containing gas and
 *                        sink particle information (positions, velocities,
 *                        accelerations, and linked list head)
 *
 * \param [in]     grid   pointer to Grid structure containing mesh geometry,
 *                        cell sizes, coordinate arrays, and domain metrics
 *
 * \return                returns the computed sink particle subcycle timestep
 *                        constrained by dynamical, velocity, and resolution
 *                        criteria across all MPI domains
 *********************************************************************** */
{
  int          i, j, k, np, dir;
  double       local_min_rad, local_max_acc, local_max_vel;
  double       global_min_rad, global_max_acc, global_max_vel;
  double       xpl, ypl, zpl, xpg, ypg, zpg;
  double       Lx, Ly, Lz, dt;
  double       local_dt, global_dt;
  double       *xp_loc, *xp_glob, dx, dy, dz, rad;
  Particle     *allP, *p_loc, *p_glob;
  particleNode *curr;
  long int     np_glob;
  double       min_cell_length = 1.e30;
  double       global_min_dx_dv, local_min_dx;
  
  Boundary(d, 0, grid);
  
  dt = g_dt;
  local_dt = g_dt;

  Lx = g_domLength[IDIR];
  Ly = g_domLength[JDIR];
  Lz = g_domLength[KDIR];
  
  global_max_vel = 0.0;
  local_max_acc = 0.0;
  local_min_rad = sqrt(Lx*Lx + Ly*Ly + Lz*Lz);
  global_min_dx_dv = 1e99;
  
  allP    = GatherAllParticles(d, grid);
  np_glob = p_nparticles;
  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  
  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles,&np_glob,1,MPI_LONG,MPI_SUM,MPI_COMM_WORLD);
  #endif
  
  curr = d->PHead;
  PARTICLES_LOOP(curr,d->PHead){
    p_loc = &(curr->p);
    xp_loc = p_loc->coord;
    
    local_min_dx  = 1e99;
    local_max_vel = 0.;
    DIM_LOOP(dir){ 
      local_max_acc = MAX(fabs(p_loc->acc[dir]), local_max_acc);
      
      if (dir == IDIR){
        dx = grid->dx[dir][p_loc->cell[dir]];
      }else if (dir ==JDIR){
        #if GEOMETRY == CARTESIAN || GEOMETRY == CYLINDRICAL
          dx = grid->dx[dir][p_loc->cell[dir]];
        #elif GEOMETRY == POLAR || GEOMETRY == SPHERICAL
          dx = grid->x[IDIR][p_loc->cell[IDIR]]*grid->dx[dir][p_loc->cell[dir]];
        #endif
      }else if (dir == KDIR){
      
        #if GEOMETRY == CARTESIAN || GEOMETRY == POLAR
          dx = grid->dx[dir][p_loc->cell[dir]];
        #elif GEOMETRY == CYLINDRICAL || GEOMETRY == SPHERICAL
          dx = grid->x[IDIR][p_loc->cell[IDIR]]*sin(grid->x[JDIR][p_loc->cell[JDIR]])*grid->dx[dir][p_loc->cell[dir]];
        #endif
      }
      #if GEOMETRY == CARTESIAN
      local_max_vel = MAX(fabs(p_loc->speed[dir]),local_max_vel);
      #else      
      local_max_vel = MAX(fabs(p_loc->speed_cart[dir]),local_max_vel);
      #endif

      local_min_dx = MIN(local_min_dx, dx);
    }

    if (local_max_vel > 1.e-15){
      global_min_dx_dv = MIN(global_min_dx_dv,local_min_dx/local_max_vel);
    }else{
      global_min_dx_dv = 1e33;
    }
    global_max_vel   = MAX(global_max_vel, local_max_vel);
    
    for (np=0; np<np_glob; np++){
      p_glob = &(allP[np]);
      xp_glob = p_glob->coord;
      
      if (p_loc->id != p_glob->id){
        #if GEOMETRY == CARTESIAN
        dx = xp_loc[IDIR] - xp_glob[IDIR];
        dy = xp_loc[JDIR] - xp_glob[JDIR];
        dz = xp_loc[KDIR] - xp_glob[KDIR];

        #if SINK_BOUNDARY == PERIODIC
          CorrectForPeriodicBC(&dx, &dy, &dz);
        #endif
        
        #else
        TO_CART_COORD(xp_loc[IDIR], xp_loc[JDIR], xp_loc[KDIR],
                      xpl, ypl, zpl);

        TO_CART_COORD(xp_glob[IDIR], xp_glob[JDIR], xp_glob[KDIR],
                      xpg, ypg, zpg);
        dx = xpl - xpg;
        dy = ypl - ypg;
        dz = zpl - zpg;
        #endif
        
        rad = sqrt(DIM_EXPAND(dx*dx, + dy*dy, + dz*dz));
        
        local_min_rad = MIN(rad, local_min_rad);
      }
    }
  }

  
  // Time step based on maxium acceleration
  if (local_min_rad > 1e-15 && local_max_acc > 0.){
    local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*sqrt(local_min_rad/local_max_acc));
  }
  
  
  // Time step based on maximum particle velocity
  if (local_min_rad > 1e-15 && global_max_vel > 0.){
    //local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*0.5*min_cell_length/global_max_vel);
    local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*0.5*global_min_dx_dv);
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(&local_dt,&global_dt,1,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD);
  #else
    global_dt = local_dt;
  #endif
  
  dt = global_dt;
  
  FreeArray1D((void *) allP);
  
  return dt;
  
}
