/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \file
 * \brief Sink particle outflow feedback module.
 *
 * This file implements bipolar outflow injection from sink particles
 * into the surrounding gas. The module distributes mass and momentum
 * into a conical region aligned with each sink particle angular momentum
 * vector and updates the hydrodynamic variables accordingly.
 *
 * The implementation includes helper functions for radial/angular
 * weighting, velocity shaping, and the main sink outflow injection
 * routine.
 *
 * \authors  A. Mandal (amandal@aip.de)
 * \date     Apr 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

#ifndef SINK_OUTFLOW_RADIUS
  #define SINK_OUTFLOW_RADIUS  16
#endif

#ifndef SINK_OUTFLOW_ANGLE
  #define SINK_OUTFLOW_ANGLE   30
#endif

#ifndef UNIT_MASS
  #define  UNIT_MASS ((UNIT_DENSITY)*POW3(UNIT_LENGTH))
#endif

/* ********************************************************************* */
double CalculateOutflowDensity(double M_out, double r_out, double theta_out)
/*!
 * Compute the normalization constant for the outflow density profile.
 *
 * The normalization ensures that the integrated mass injected inside the
 * outflow cone matches the total prescribed outflow mass \f$M_{\rm out}\f$.
 * The density is normalized over a finite spherical sector defined by
 * radius \f$r_{\rm out}\f$ and opening angle \f$\theta_{\rm out}\f$.
 *
 * \param [in] M_out     total mass to be injected
 * \param [in] r_out     outflow radius
 * \param [in] theta_out opening angle of the bipolar cone
 *
 * \return normalization factor for the density distribution
 *********************************************************************** */
{
  double int_r, int_theta, norm;
  
  int_r = POW3(r_out/CONST_PI)*(POW2(CONST_PI)-4.);
  int_theta = 4.*theta_out*(CONST_PI*sin(theta_out)-2.*theta_out)/(POW2(CONST_PI)-4.*POW2(theta_out));
  
  norm = M_out/(2.*CONST_PI*int_r*int_theta);
  
  return norm;
}

/* ********************************************************************* */
double CalculateMassShape(double rad, double r_out, double theta, double theta_out)
/*!
 * Radial and angular weighting function for mass injection.
 *
 * The function defines a smooth spatial profile for injected mass using
 * sinusoidal radial dependence and cosine angular tapering to avoid
 * sharp discontinuities in the outflow region.
 *
 * \param [in] rad        radial distance from sink
 * \param [in] r_out      outflow radius
 * \param [in] theta      polar angle relative to outflow axis
 * \param [in] theta_out  opening angle of the outflow cone
 *
 * \return dimensionless weighting factor in [0,1]
 *********************************************************************** */
{
  return sin(CONST_PI*rad/r_out)*cos(0.5*CONST_PI*(theta/theta_out));
}

/* ********************************************************************* */
double AngularSmoothing(double theta, double theta_out)
/*!
 * Angular tapering function for outflow collimation.
 *
 * Provides smooth decay of injected quantities toward the edge of the
 * outflow cone. The function is compactly supported within
 * \f$|\theta| \le \theta_{\rm out}\f$.
 *
 * \param [in] theta      polar angle
 * \param [in] theta_out  opening angle of the outflow cone
 *
 * \return smoothing factor in [0,1]
 *********************************************************************** */
{
  if (fabs(theta) <= theta_out){
    return cos(0.5*CONST_PI*theta/theta_out);
  }else{
    return 0.;
  }
}

/* ********************************************************************* */
double CalculateVelocityShape(double rad, double r_out, 
                              double theta, double theta_out)
/*!
 * Angular modulation function for outflow velocity profile.
 *
 * The velocity field is shaped by combining two angular smoothing
 * functions with different taper widths to produce a centrally
 * concentrated bipolar jet structure.
 *
 * \param [in] rad        radial distance from sink (unused directly)
 * \param [in] r_out      outflow radius
 * \param [in] theta      polar angle relative to outflow axis
 * \param [in] theta_out  opening angle of the outflow cone
 *
 * \return velocity weighting factor
 *********************************************************************** */
{
  double velShape;
  
  velShape = 0.25*AngularSmoothing(theta,theta_out) 
           + 0.75*AngularSmoothing(theta,theta_out/6.);
  
  return velShape;
}

/* ********************************************************************* */
void SinkOutflow(Data *d, timeStep *Dts, Grid *grid)
/*!
 * Inject bipolar outflow from sink particles into the surrounding gas.
 *
 * The routine deposits mass and momentum from sink particles into grid
 * cells located inside a conical outflow region aligned with the sink
 * angular momentum vector. The injected material follows prescribed
 * radial and angular weighting functions to ensure smooth feedback.
 *
 * For each sink particle, a fraction of its accretion rate is converted
 * into outflow mass:
 *
 * \f[
 *   \Delta M_{\rm out} = \epsilon_{\rm out} \dot{M}_{\rm sink} \Delta t
 * \f]
 *
 * where \f$\epsilon_{\rm out}\f$ is the outflow efficiency parameter.
 *
 * The gas variables are updated in conservative form by adding mass and
 * momentum contributions inside the injection region:
 *
 * \f[
 *   \rho^{n+1} = \rho^n + \frac{\Delta m}{\Delta V}, \quad
 *   (\rho \mathbf{v})^{n+1} =
 *   \frac{\rho^n \mathbf{v}^n + \Delta m \mathbf{v}_{\rm out}}
 *        {\rho^n + \Delta m}
 * \f]
 *
 * The outflow velocity is aligned with the sink angular momentum vector
 * and modulated by spatial tapering functions to ensure smooth injection
 * within the bipolar cone.
 *
 * Sink particle masses are reduced consistently to conserve total mass.
 * A CFL-like constraint is also updated based on the maximum induced
 * velocity in the injection region.
 *
 * Periodic boundary conditions are handled using minimum-image corrections
 * when computing particle–cell separations.
 *
 * \param [in,out] d     pointer to Data structure
 * \param [in,out] Dts   pointer to timestep structure (updated)
 * \param [in]     grid  pointer to Grid structure
 *
 * \note The routine is only active for sink particles older than the
 *       injection delay time to avoid initialization transients.
 *
 * \attention This routine directly modifies conservative variables and
 *            must be followed by a consistent boundary update.
 *********************************************************************** */
{
  int   i, j, k, nv, dir, np;
  long int np_glob;
  double  *x, *y, *z;
  double r_out, theta_out, M_out, rho_out, v_out, v_out_norm, mass_out_frac = 0.3;
  double dm, dvol;
  double min_cell_length=1e99;
  double dx, dy, dz;
  Particle *p, *allP, *p_loc;
  particleNode *curr;
  double xp, yp, zp;
  double rad, theta;
  double dot, mag;
  double L_vec[3], coord_vec[3], unit_vec[3], vel_vec[3];
  double vx, vy, vz;
  double mass_del;
  
  RBox dom_box;
  RBoxDefine(IBEG,IEND,JBEG,JEND,KBEG,KEND,CENTER,&dom_box);
  
  ConsToPrim3D (d->Uc, d->Vc, d->flag, &dom_box, grid);
  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  
  r_out = SINK_OUTFLOW_RADIUS*min_cell_length;
  theta_out = SINK_OUTFLOW_ANGLE*CONST_PI/180.;
  v_out_norm = (100.*1e5/UNIT_VELOCITY)/sqrt(0.5*CONST_Msun/UNIT_MASS);
  
  x = grid->x[IDIR];
  y = grid->x[JDIR];
  z = grid->x[KDIR];

  allP = GatherAllParticles(d, grid);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  double xc, yc, zc;
  double fac;
  double max_invDts = 1e-18;
  if (prank == 0) printf("Entering outflow module...\n");
  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    
    /*stop outflow just after sink creation */
    if (p->tinj >= g_time) continue;
    
    xp = p->coord[IDIR];
    yp = p->coord[JDIR];
    zp = p->coord[KDIR];
    
    /* calculate fraction of accreted mass to be injected */
    M_out = p->mdot*mass_out_frac*g_dt;
    
    /* calculate outflow density */
    rho_out = CalculateOutflowDensity(M_out,r_out,theta_out);
    
    mass_del = 0.;
    
    DOM_LOOP(k,j,i){
      xc = x[i];
      yc = y[j];
      zc = z[k];
      
      dx = xc - xp;
      dy = yc - yp;
      dz = zc - zp;
      
      #if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      
      rad = sqrt(dx*dx + dy*dy + dz*dz);
      if (rad <= r_out){
        /*construct angmom vector*/
        DIM_LOOP(dir) L_vec[dir] = p->angmom[dir];
        
        /*construct position vector of the wrt particle position */
        coord_vec[IDIR] = dx;
        coord_vec[JDIR] = dy;
        coord_vec[KDIR] = dz;
        
        /* calculate unit vector along the cone */  
        DIM_LOOP(dir) unit_vec[dir] = coord_vec[dir]/sqrt(DOT_PRODUCT(coord_vec,coord_vec));
        
        /*construct outflow velocity normalization vector */
        DIM_LOOP(dir) vel_vec[dir] = v_out_norm*sqrt(p->mass)*unit_vec[dir];
        
        /* find dot product between L.R */
        dot = DOT_PRODUCT(L_vec,coord_vec);
        /* find |L||R| */
        mag = sqrt(DOT_PRODUCT(L_vec,L_vec))*sqrt(DOT_PRODUCT(coord_vec,coord_vec));
        
        /*find the angle between L and R from dot product rule cos(theta) = L.R/|L||R| */
        theta = acos(dot/mag);
        
        /* if the angle of the cell wrt particle L lies between the openinig angle */
        if ((theta <= theta_out) || (theta >= CONST_PI -theta_out)){
          if (theta >= CONST_PI - theta_out) theta = CONST_PI - theta;
          
          dvol = grid->dV[k][j][i];
          
          /* calculate mass of the outflow gas for this cell */
          dm = rho_out*CalculateMassShape(rad,r_out,theta,theta_out)*dvol;
            
          mass_del += dm;
          
          /*calculte velocity of the outflowing gas for this cell*/  
          vx = vel_vec[IDIR]*CalculateVelocityShape(rad,r_out,theta,theta_out);
          vy = vel_vec[JDIR]*CalculateVelocityShape(rad,r_out,theta,theta_out);
          vz = vel_vec[KDIR]*CalculateVelocityShape(rad,r_out,theta,theta_out);
            
          /* modify mass and momentum for this cell */  
          d->Vc[VX1][k][j][i] = (d->Vc[RHO][k][j][i]*d->Vc[VX1][k][j][i]*dvol + dm*vx)/(dvol*d->Vc[RHO][k][j][i] + dm);            
          d->Vc[VX2][k][j][i] = (d->Vc[RHO][k][j][i]*d->Vc[VX2][k][j][i]*dvol + dm*vy)/(dvol*d->Vc[RHO][k][j][i] + dm);
          d->Vc[VX3][k][j][i] = (d->Vc[RHO][k][j][i]*d->Vc[VX3][k][j][i]*dvol + dm*vz)/(dvol*d->Vc[RHO][k][j][i] + dm);
          d->Vc[RHO][k][j][i] += (dm/dvol);
          
          fac = fabs(d->Vc[VX1][k][j][i])/grid->dx[IDIR][i]
              + fabs(d->Vc[VX2][k][j][i])/grid->dx[JDIR][j]
              + fabs(d->Vc[VX3][k][j][i])/grid->dx[KDIR][k];
          max_invDts = MAX(max_invDts, fac);
        }
      }
    }
    
    #ifdef PARALLEL
      MPI_Barrier(MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE,&mass_del,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    #endif
    
    PARTICLES_LOOP(curr,d->PHead){
      p_loc = &(curr->p);
      if (p_loc->id == p->id){
        p_loc->mass -= mass_del;
        break;
      }
    }
  }
  
  #ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &max_invDts, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif
  Dts->invDt_hyp = MAX(Dts->invDt_hyp, max_invDts);

  PrimToCons3D(d->Vc, d->Uc, &dom_box, grid);
  Boundary(d, 0, grid);

  
  if (prank==0) printf("Leaving outflow module.\n");
  
  FreeArray1D((void *) allP);
}
