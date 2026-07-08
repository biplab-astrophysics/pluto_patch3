#include "pluto.h"

#define UNIT_MASS  ((UNIT_DENSITY)*POW3(UNIT_LENGTH))
#define UNIT_TIME  ((UNIT_LENGTH)/(UNIT_VELOCITY))

static double TrilinearInterpolation(double x, double y, double z, Grid *grid, double ***u);
static int find_nearest_index(double *arr, int size, double value);

/* ********************************************************************* */
void BondiAccretion(Data *d, Grid *grid)
/*!
 *********************************************************************** */
{
  int          i, j, k, dir, np;
  int          ii, jj, kk;
  int          ip, jp, kp;
  Particle     *allP, *p, *p_loc;
  double       dx, dy, dz;
  double       xcm, ycm, zcm, vxcm, vycm, vzcm, mass, mass_add;
  double       r, dens, pres, cs2, cs, dens_thresh, dens_thresh_factor, gamma;
  particleNode *currNode;
  RBox         box;
  double       r_acc, rK, min_cell_length = 1.e99;
  long int     np_glob;

  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
  rK = 0.5*r_acc;

  /* Find density threshold pre-factor */  
  dens_thresh_factor = CONST_PI/(4.0*REDUCED_G*POW2(r_acc));
  
    
  allP = GatherAllParticles(d, grid);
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
  double rho_mean, denominator, numerator, mass_in, mass_tot;
  double rho_inf, v_inf, c_inf;
  double vx1_inf, vx2_inf, vx3_inf;
  double dens_host, v1_host, v2_host, v3_host, prs_host, cs_host, gamma_host;
  int    proc_host;
  double Mdot, dM, dm, dmc, dmi;
  double x1l, x2l, x3l, x1r, x2r, x3r;
  double dx1, dx2, dx3, x11, x21, x31;
  double v11, v21, v31, dr1, dr2, dr3;
  double dv1, dv2, dv3;
  double j1, j2, j3;
  double r_min;
  double e_sp, j_sp;
  int    ncell_exclude;
  double x1_cm, x2_cm, x3_cm;
  double r_BH, alpha;
  double p1_add, p2_add, p3_add;
  double dp1c, dp2c, dp3c, dp1i, dp2i, dp3i;
  double dec, dei; 
  double mass_rem, mass_new, dens_old, dens_new;
  double p1_rad, p2_rad, p3_rad;
  double p1_rad_new, p2_rad_new, p3_rad_new;
  double p1_trans, p2_trans, p3_trans;
  double p1_new, p2_new, p3_new, v1_new, v2_new, v3_new;
  double p1_old, p2_old, p3_old;
  double year = 3600.*24.*365.25;
  


  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  
  ConsToPrim3D (d->Uc, d->Vc, d->flag, &box, grid);
  Boundary(d, 0, grid);

  for (np=0; np<np_glob; np++){
    p = &(allP[np]);
    
    if (prank==p->proc){
      proc_host = prank;
      
      ip = p->cell[IDIR];
      jp = p->cell[JDIR];
      kp = p->cell[KDIR];
    
      /*
      dens_host = d->Vc[RHO][kp][jp][ip];
      v1_host   = d->Vc[VX1][kp][jp][ip];
      v2_host   = d->Vc[VX2][kp][jp][ip];
      v3_host   = d->Vc[VX3][kp][jp][ip];
      */
      
      dens_host = TrilinearInterpolation(p->coord[0], p->coord[1], p->coord[2], grid, d->Vc[RHO]);
      v1_host = TrilinearInterpolation(p->coord[0], p->coord[1], p->coord[2], grid, d->Vc[VX1]);
      v2_host = TrilinearInterpolation(p->coord[0], p->coord[1], p->coord[2], grid, d->Vc[VX2]);
      v3_host = TrilinearInterpolation(p->coord[0], p->coord[1], p->coord[2], grid, d->Vc[VX3]);

      #if EOS != ISOTHERMAL
      prs_host = d->Vc[PRS][kp][jp][ip];
      #endif

      #if (EOS == IDEAL)
        gamma_host = g_gamma;
        cs_host = sqrt(gamma_host*prs_host/dens_host);
      #elif (EOS == ISOTHERMAL)
        gamma_host = 1.0;
        cs_host = g_isoSoundSpeed;
      #elif (EOS == POLYTROPIC)
        gamma_host = Gamma(dens_host);
        cs_host = sqrt(gamma_host*prs_host/dens_host);
      #else
        #error Sink particle module is not compartible with the selected EOS.
      #endif

      printf("%d %.3e %.3e %.3e %.3e\n",prank,dens_host,v1_host,v2_host,v3_host);
    }

    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &proc_host, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Bcast(&dens_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&v1_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&v2_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&v3_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&prs_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&gamma_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    MPI_Bcast(&cs_host, 1, MPI_DOUBLE, proc_host, MPI_COMM_WORLD);
    #endif
    
    
    vx1_inf = p->speed[IDIR] - v1_host;
    vx2_inf = p->speed[JDIR] - v2_host;
    vx3_inf = p->speed[KDIR] - v3_host;
    
    v_inf = sqrt(POW2(vx1_inf) + POW2(vx2_inf) + POW2(vx3_inf));
    c_inf = cs_host;
    gamma = gamma_host;
    
    numerator = 0.;
    denominator = 0.;
    mass_in = 0.;
    DOM_LOOP(k,j,i){
      #if !UNIFORM_CARTESIAN_GRID
        min_cell_length = MIN(grid->dx[IDIR][i],
                          MIN(grid->dx[JDIR][j],
                              grid->dx[KDIR][k]));
        r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
        rK = 0.5*r_acc;
      #endif
      
      dx = grid->x[IDIR][i] - p->coord[IDIR];
      dy = grid->x[JDIR][j] - p->coord[JDIR];
      dz = grid->x[KDIR][k] - p->coord[KDIR];

      #if SINK_BOUNDARY == PERIODIC
      CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      r = sqrt(dx*dx + dy*dy + dz*dz);
      
      if (r<= r_acc){
        numerator += d->Vc[RHO][k][j][i]*exp(-r/rK);
        denominator += exp(-r/rK);
        mass_in += d->Vc[RHO][k][j][i]*grid->dV[k][j][i];
      }
    }
    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &numerator, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &denominator, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &mass_in, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
    
    rho_mean = numerator/denominator;
    mass_tot = mass_in + p->mass;

    r_BH = CalculateBondiHoyleRadius(mass_tot, v_inf, c_inf);
    
    alpha = GetBondiAlpha(1.2*min_cell_length/r_BH, gamma);
    rho_inf = rho_mean/alpha;
    
    Mdot = CalculateBondiHoyleAccretionRate(mass_tot, rho_inf, v_inf, c_inf, gamma);

    if (prank==0) printf("%.5e %.3e %.3e %.3e %.3e\n",Mdot*(UNIT_MASS/CONST_Msun)*year/UNIT_TIME, mass_tot, rho_inf, v_inf, c_inf);

    dM = Mdot*g_dt;

    
    mass_add = 0.;
    p1_add = 0.;
    p2_add = 0.;
    p3_add = 0.;
    x1_cm = 0.;
    x2_cm = 0.;
    x3_cm = 0.;
    
    DOM_LOOP(k,j,i){
      #if !UNIFORM_CARTESIAN_GRID
        min_cell_length = MIN(grid->dx[IDIR][i],
                          MIN(grid->dx[JDIR][j],
                              grid->dx[KDIR][k]));
        r_acc = SINK_ACCRETION_RADIUS*min_cell_length;
        rK = 0.5*r_acc;
      #endif
      
      dx = grid->x[IDIR][i] - p->coord[IDIR];
      dy = grid->x[JDIR][j] - p->coord[JDIR];
      dz = grid->x[KDIR][k] - p->coord[KDIR];

      #if SINK_BOUNDARY == PERIODIC
      CorrectForPeriodicBC(&dx, &dy, &dz);
      #endif
      r = sqrt(dx*dx + dy*dy + dz*dz);
      
      if (r<= r_acc){
        dm = dM*exp(-r/rK)/denominator;
        
        x1l = grid->xl[IDIR][i]; x1r = grid->xr[IDIR][i];
        x2l = grid->xl[JDIR][j]; x2r = grid->xr[JDIR][j];
        x3l = grid->xl[KDIR][k]; x3r = grid->xr[KDIR][k];
        
        dx1 = (x1r-x1l)/8.0;
        dx2 = (x2r-x2l)/8.0;
        dx3 = (x3r-x3l)/8.0;
        
        dmc = d->Vc[RHO][k][j][i]*grid->dV[k][j][i];
        dp1c = dmc*(d->Vc[VX1][k][j][i]-p->speed[IDIR]);
        dp2c = dmc*(d->Vc[VX2][k][j][i]-p->speed[JDIR]);
        dp3c = dmc*(d->Vc[VX3][k][j][i]-p->speed[KDIR]);
        
        dec = ((POW2(dp1c) + POW2(dp2c) + POW2(dp3c))/(2.*dmc)) + (d->Gpot[k][j][i]*dmc);

        dmi  = dmc/POW3(8.0);
        dp1i = dp1c/POW3(8.0);
        dp2i = dp2c/POW3(8.0);
        dp3i = dp3c/POW3(8.0);
        dei  = dec/POW3(8.0);
        
        ncell_exclude = 0;
        
        if (r > min_cell_length){
          for (kk=0; kk<8; kk++){
            for (jj=0; jj<8; jj++){
              for (ii=0; ii<8; ii++){
                x11 = x1l + dx1*((double)ii+0.5);
                x21 = x2l + dx2*((double)jj+0.5);
                x31 = x3l + dx3*((double)kk+0.5);
              
                // specific energy
                e_sp = dei/dmi;
              
                if (e_sp > 0.){
                  ncell_exclude ++;
                  continue;
                }
              
                v11 = dp1i/dmi;
                v21 = dp2i/dmi;
                v31 = dp3i/dmi;
              
                dr1 = x11 - p->coord[IDIR];
                dr2 = x21 - p->coord[JDIR];
                dr3 = x31 - p->coord[KDIR];
              
                dv1 = v11;
                dv2 = v21;
                dv3 = v31;
              
                // specific angular momentum
                j1 = dr2*dv3 - dr3*dv2;
                j2 = dr3*dv1 - dr1*dv3;
                j3 = dr1*dv2 - dr2*dv1;
              
                j_sp = sqrt(POW2(j1)+POW2(j2)+POW2(j3));

                r_min = -(REDUCED_G*p->mass/(2.*e_sp))*(1. - sqrt(1. + (2.*j_sp*e_sp/POW2(REDUCED_G*p->mass))));   
                if (r_min > min_cell_length/4.){
                  ncell_exclude += 1;
                }
              }
            }
          }// end loop over subcells 
        }
        ncell_exclude = 0;
        dm = dm*(1.-(double)ncell_exclude/POW3(8.)); 
        mass_rem = MIN(dm, dmc*0.25); // Cap on no more than 25% of total gas mass
        mass_add += mass_rem;
        
        mass_new = (dmc - mass_rem);
        dens_old = d->Vc[RHO][k][j][i];
        dens_new = mass_new/grid->dV[k][j][i];
        
        x1_cm += mass_rem*dx;
        x2_cm += mass_rem*dy;
        x3_cm += mass_rem*dz;
        
        // decompose momentum into radial and transverse components
        p1_rad = (dp1c*dx)*dx/POW2(r);
        p2_rad = (dp2c*dy)*dy/POW2(r);
        p3_rad = (dp3c*dz)*dz/POW2(r);
        
        p1_trans = dp1c - p1_rad;
        p2_trans = dp2c - p2_rad;
        p3_trans = dp3c - p3_rad;
        
        
        // reduce the radial momentum by accreted momentum
        p1_rad_new = (p1_rad - (p1_rad*mass_rem/dmc));
        p2_rad_new = (p2_rad - (p2_rad*mass_rem/dmc));
        p3_rad_new = (p3_rad - (p3_rad*mass_rem/dmc));
        
        p1_add += p1_rad*mass_rem/dmc;
        p2_add += p2_rad*mass_rem/dmc;
        p3_add += p3_rad*mass_rem/dmc;
        
        // Calculate new momentum based on the
        // new radial and unchaned transverse momentum
        p1_new = p1_rad_new + p1_trans;
        p2_new = p2_rad_new + p2_trans;
        p3_new = p3_rad_new + p3_trans;
        
        // Calculate the new velocity of the gas in lab frame
        v1_new = p->speed[IDIR] + (p1_new/mass_new);
        v2_new = p->speed[JDIR] + (p2_new/mass_new);
        v3_new = p->speed[KDIR] + (p3_new/mass_new);
        
        // update primitive variables
        d->Vc[RHO][k][j][i] = dens_new;
        //d->Vc[VX1][k][j][i] = v1_new;
        //d->Vc[VX2][k][j][i] = v2_new;
        //d->Vc[VX3][k][j][i] = v3_new;
        
        #if EOS != ISOTHERMAL
          prs_old = d->Vc[PRS][k][j][i];
          d->Vc[PRS][k][j][i] = (dens_new/dens_old)*prs_old;
        #endif
        
        
      }
    }
    
    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &mass_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &x1_cm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &x2_cm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &x3_cm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &p1_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &p2_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &p3_add, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif

    currNode = d->PHead;
    PARTICLES_LOOP(currNode, d->PHead){
      p_loc = &(currNode->p);
      if (p_loc->id == p->id){
        p_loc->mdot = mass_add/g_dt;
        mass_add += p->mass;
        
        x1_cm  = x1_cm/mass_add;
        x2_cm  = x2_cm/mass_add;
        x3_cm  = x3_cm/mass_add;
        
        vxcm = p1_add/mass_add;
        vycm = p2_add/mass_add;
        vzcm = p3_add/mass_add;
      
        p1_old = p_loc->mass*p_loc->speed[IDIR];
        p2_old = p_loc->mass*p_loc->speed[JDIR];
        p3_old = p_loc->mass*p_loc->speed[KDIR];
        
        p_loc->mass = mass_add;
      
        x_old = p_loc->coord[IDIR];
        y_old = p_loc->coord[JDIR];
        z_old = p_loc->coord[KDIR];
        
        // update the old arrays
        DIM_LOOP(dir){
          p_loc->coord_old[dir]  = p_loc->coord[dir];
          p_loc->speed_old[dir]  = p_loc->speed[dir];
          p_loc->angmom_old[dir] = p_loc->angmom[dir];
        }
        
        
        // update positions of the particle 
        
        p_loc->coord[IDIR] += x1_cm;
        p_loc->coord[JDIR] += x2_cm;
        p_loc->coord[KDIR] += x3_cm;
        
        
        
        p1_new = p1_old + p1_add;
        p2_new = p2_old + p2_add;
        p3_new = p3_old + p3_add;
        
        p_loc->speed[IDIR] = p1_new/p_loc->mass;
        p_loc->speed[JDIR] = p2_new/p_loc->mass;
        p_loc->speed[KDIR] = p3_new/p_loc->mass;
        
        //DIM_LOOP(dir){
        //  p_loc->speed[dir] = 0.;
          //p_loc->coord[dir] = 1e-15;
        //}
        
        // update velocity of the particle
        
        p_loc->speed[IDIR] += vxcm;
        p_loc->speed[JDIR] += vycm;
        p_loc->speed[KDIR] += vzcm;
        
        // update spin of the particle (not that it is not orbital angular momentum
        
        p_loc->angmom[IDIR] += ang_x - p_loc->mass*((p_loc->coord[JDIR]-y_old)*p_loc->speed[KDIR] - (p_loc->coord[KDIR]-z_old)*p_loc->speed[JDIR]);
        p_loc->angmom[JDIR] += ang_y - p_loc->mass*((p_loc->coord[KDIR]-z_old)*p_loc->speed[IDIR] - (p_loc->coord[IDIR]-x_old)*p_loc->speed[KDIR]);
        p_loc->angmom[KDIR] += ang_z - p_loc->mass*((p_loc->coord[IDIR]-x_old)*p_loc->speed[JDIR] - (p_loc->coord[JDIR]-y_old)*p_loc->speed[IDIR]);
        
        Particles_LocateCell(p_loc->coord,p_loc->cell,grid);
      }
      
      
    }
    
    #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
    #endif
    
  }
  
  Particles_Boundary(d, grid);
  Particles_BoundaryExchange(d,grid);
  /* ======== accretion loop end here =========== */  

  /* fix the conservative varibale array from the primitive values
     that have been modified inside the accretion loop */
  Boundary(d, 0, grid);
  PrimToCons3D(d->Vc, d->Uc, &box, grid);
  

  FreeArray1D((void *) allP);
}


static double TrilinearInterpolation(double xp1, double xp2, double xp3, Grid *grid, double ***u)
{
  int i, j, k;
  int ic, jc, kc;

  double *x1 = grid->x[IDIR];
  double *x2 = grid->x[JDIR];
  double *x3 = grid->x[KDIR];

  ic = find_nearest_index(x1, NX1_TOT, xp1);
  jc = find_nearest_index(x2, NX2_TOT, xp2);
  kc = find_nearest_index(x3, NX3_TOT, xp3);


  if (x1[ic]>xp1) ic = ic-1;
  if (x2[jc]>xp2) jc = jc-1;
  if (x3[kc]>xp3) kc = kc-1;

  double x1d, x2d, x3d;

  x1d = (xp1-x1[ic])/(x1[ic+1]-x1[ic]);
  x2d = (xp2-x2[jc])/(x2[jc+1]-x2[jc]);
  x3d = (xp3-x3[kc])/(x3[kc+1]-x3[kc]);

  double u000, u100, u110, u010, u001, u101, u111, u011;

  u000 = u[kc][jc][ic];
  u100 = u[kc][jc][ic+1];
  u010 = u[kc][jc+1][ic];
  u110 = u[kc][jc+1][ic+1];
  u001 = u[kc+1][jc][ic];
  u101 = u[kc+1][jc][ic+1];
  u011 = u[kc+1][jc+1][ic];
  u111 = u[kc+1][jc+1][ic+1];

  double u00 = u000*(1.-x1d) + u100*x1d;
  double u01 = u001*(1.-x1d) + u101*x1d;
  double u10 = u010*(1.-x1d) + u110*x1d;
  double u11 = u011*(1.-x1d) + u111*x1d;
  
  double u0 = u00*(1.-x2d) + u10*x2d;
  double u1 = u01*(1.-x2d) + u11*x2d;

  return u0*(1.-x3d) + u1*x3d;
}

static int find_nearest_index(double *arr, int size, double value) 
{
    if (size == 0) return -1;
    if (size == 1) return 0;

    int left = 0;
    int right = size - 1;

    while (right - left > 1) {
        int mid = left + (right - left) / 2;
        if (arr[mid] == value) {
            return mid;
        } else if (arr[mid] < value) {
            left = mid;
        } else {
            right = mid;
        }
    }

    // Now compare arr[left] and arr[right] to value
    if (fabs(arr[left] - value) <= fabs(arr[right] - value)) {
        return left;
    } else {
        return right;
    }
}
