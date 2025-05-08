/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Tools needed to compute the quantities required to evolve the spectra
        and estimate the Emission coefficient.
 
 \authors B. Vaidya   (bvaidya@iiti.ac.in)\n
          A. Mignone  (mignone@to.infn.it)\n
          D. Mukherjee (dipanjan@iucaa.in)
          
 \date    July 29, 2019
 */
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#if PARTICLES_LP_SPECTRA == YES
#define PRINT_LP_DEBUG    NO

void   ApplyLorentzBoost(double, double *, double *, double *);

/* ********************************************************************* */
void Particles_LP_UpdateSpectra(Data *d, double dt, Grid *grid)
/*!
 * Computes the spectral evolution of the  particle. It detects 
 * if the particle has crossed the shock or not. If it has then the 
 * spectra is updated based on the compression ratio value of the shock.
 * Otherwise, particle spectra is just updated accounting for 
 * radiative losses.
 *
 * \param [in]   d     Pointer to the data structure.
 * \param [in]   pl    Pointer to the Particle structure.
 * \param [in]   grid  Pointer to the grid structure. 
 * \param [in]   dt    Advection Time step.
 *
 *********************************************************************** */
{
  int e;
  float p_in_shk = 0.0;
  double a_tau, b_tau;
  double delta_tau, pow_indx;
  double eta_plus = PARTICLES_LP_MICROETA;
  double npart_shk = 0.0;
  static double ***wts, ***TotpartE, ***TotpartN;
  static char ***flag_sh;
  static long int ***TotpartSHK;
  double plE, pl_rho, pl_log_rho, scrh;

  Particle *pl;
  particleNode *curNode = d->PHead;
  particleProbe probe;

/* --------------------------------------------------------
   0. Check compatibility & allocate arrays
   -------------------------------------------------------- */

#if (PHYSICS != MHD) && (PHYSICS != RMHD)
  #error LP with spectra available for MHD and RMHD only
#endif

#if (EOS != IDEAL) && (EOS != TAUB)
  #error LP with spectra available for Ideal or Taub EoS
#endif


  if (wts == NULL) {
    wts = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
    flag_sh = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, char);
    #if PARTICLES_LP_CONV_SPECTRA
    TotpartSHK = ARRAY_3D(NX3_TOT,NX2_TOT,NX1_TOT,long int); /* Tot shocked particles in cell */
    TotpartE   = ARRAY_3D(NX3_TOT,NX2_TOT,NX1_TOT,double);   /* Tot Particle energy in cell */
    TotpartN   = ARRAY_3D(NX3_TOT,NX2_TOT,NX1_TOT,double);   /* Tot nmicro in cell */
    #endif
  }

#ifdef PARALLEL
  Boundary (d, ALL_DIR, grid);
#endif

/* --------------------------------------------------------
   1. Flag shocked zones
   -------------------------------------------------------- */

  Particles_LP_FlagShock(d, flag_sh, grid);

/* --------------------------------------------------------
   2. Main particle loops
   -------------------------------------------------------- */
   /* Count total shocked particle in each cell */
  int err, ip, jp, kp, k, j, i;

#if PARTICLES_LP_CONV_SPECTRA
  TOT_LOOP(k,j,i) {
    TotpartSHK[k][j][i] = 0;   /* Number of shocked particles in a cell */
    TotpartE[k][j][i]   = 0.0;
    TotpartN[k][j][i]   = 0.0;
  } 
#endif

  PARTICLES_LOOP(curNode,d->PHead){
    pl = &(curNode->p);
  
    Particles_GetWeights(pl, pl->cell, wts, grid);
    pl_rho = Particles_Interpolate(d->Vc[RHO], wts, pl->cell);

    ip = pl->cell[0];
    jp = pl->cell[1];
    kp = pl->cell[2];
   
#if PARTICLES_LP_CONV_SPECTRA
    if ( (pl->shkflag == 1) && (pl->shk_gradp > PARTICLES_LP_SHK_GRADP)) 
         TotpartSHK[kp][jp][ip] += 1; /* Add to count for given cell */
  
    /* ----------------------------------------------------
       Check if particle lies in a cell with a intended
       UpdateUpstreamSpectra for a shock. 
       Count total cosmic ray energy density in the cell. 
       Exclude shocked particle from energy count which will
       be updated later so that to enforce later:

       Tot_plE + Tot_plE_shocked = fracE * internal energy
       ---------------------------------------------------- */
  
    if (    (TotpartSHK[kp][jp][ip] > 0) && !((pl->shkflag == 1) 
         && (pl->shk_gradp > PARTICLES_LP_SHK_GRADP)) ){
      Particles_LP_IntegrateSpectra(pl, pl_rho, &plE);
      TotpartE[kp][jp][ip] += plE;
      TotpartN[kp][jp][ip] += pl->nmicro;
    }

#endif /* PARTICLES_LP_CONV_SPECTRA */

  } /* end PARTICLES_LOOP() */

  PARTICLES_LOOP(curNode, d->PHead){
    pl = &(curNode->p);

    double density_old  = pl->density;
    double pressure_old = pl->pressure;
    double lorG_old     = pl->lorG;
    double cr_old       = pl->cr;
    char   prev_shkflag = pl->shkflag;

    Particles_LP_FixValue(pl, &probe, d, grid);  // This will recompute pl->pressure, density

    ip = pl->cell[0];
    jp = pl->cell[1];
    kp = pl->cell[2];

    pl_log_rho =  log(pl->density/density_old);

  /* ------------------------------------------------------
     2a. Integrate alpha and beta to get a and coefficients
     ------------------------------------------------------ */
    a_tau = (-1./3.0)*pl_log_rho;       /* Eq [20]. */
    
    if (a_tau != a_tau){
      printLog("! Particles_LP_Spectra() : NaN in a_tau : lgold = %12.5e, lgnew = %12.5e\n",
              lorG_old, pl->lorG);
    }
    
    #if PHYSICS == MHD || PHYSICS == RMHD
    b_tau = 0.5*g_dt*(cr_old/lorG_old + pl->cr/pl->lorG*exp(-a_tau)); /* Eq [23]. */
     
    if(b_tau != b_tau){
      printLog("! Particles_LP_Spectra() : NaN \n");
      printLog("ID: %ld, speeds: %le %le %le %le \n",pl->id,
            pl->speed[IDIR],pl->speed[JDIR],pl->speed[KDIR]); 
      printLog("abort!\n");
      QUIT_PLUTO(1);
    }
    #endif

    p_in_shk = flag_sh[kp][jp][ip];

  /* ------------------------------------------------------
     2b. Particle is inside shock: compute rho_min and
         rho_max to estimate of compression ratio
     ------------------------------------------------------ */

    if (p_in_shk > 0){
      double delx, dely, delz, dx2, dy2 = 0.0, dz2 = 0.0;
      double deltas, deltap;

      delx = (pl->coord[IDIR] - pl->coord_old[IDIR]);
      dx2 = delx*delx;

      dely = (pl->coord[JDIR] - pl->coord_old[JDIR]);
      dy2 = dely*dely;

      #if DIMENSIONS == 3
      delz = (pl->coord[KDIR] - pl->coord_old[KDIR]);
      dz2 = delz*delz;
      #endif

/* !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   In Particles_LP_Spectra(), the quantity "rad" is computed as the
   radial distance of a particle from the coordinate origin.
   Immediately after "rad" is used to compute

    deltas = |x - xold| / rad

   and then

    pl->shk_gradp = deltap/deltas


DMJul15 : Change this to match gradient check as per fluid convention
          of undivided gradient. It is defined as
          deltap = (pl->pressure - pl->Vshk_upst[PRS])/pl->Vshk_upst[PRS]

          If it is a true shock crossing then:
          pl->pressure > pl_Vshk_upst[PRS]

          deltap is compared with PARTICLES_LP_SHK_GRADP   

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! */

      Particles_LP_SampleShock (pl, &probe, grid);

      deltap  = fabs(pl->pressure - pl->Vshk_upst[PRS])/pl->Vshk_upst[PRS];

      if (pl->shk_gradp < 0.0) pl->shk_gradp = deltap;
      if (deltap > pl->shk_gradp) pl->shk_gradp = deltap;
 
      if (pl->shk_gradp != pl->shk_gradp){
        printLog("! Particles_LP_Spectra(): NaN in gradP;");
        printLog (" deltap = %f;  pl->shk_gradp = %f\n",
               deltap, pl->shk_gradp);
        printLog ("p, pold = %12.6e  %12.6e\n", pl->pressure, pressure_old);
        Particles_Display(pl);
        QUIT_PLUTO(1);
      }
      pl->shkflag = 1;
      continue;
    }
    
  /* ------------------------------------------------------
     2c. Particle is just out of shock: update spectrum.
     ------------------------------------------------------ */

    pl->shkflag = 0;

    if ((prev_shkflag == 1) && (pl->shk_gradp > PARTICLES_LP_SHK_GRADP) ) {
      
      #if PRINT_LP_DEBUG    
      printLog("Particles INFO : %d, Co-ordinates : [%f, %f, %f], GradP_Shk = %f\n",
             pl->id,
             pl->coord[IDIR], pl->coord[JDIR], pl->coord[KDIR], pl->shk_gradp);
      #endif
  
    /* ----------------------------------------------------
       2d. Classical MHD case.
           Here '1' and '2' label the upstream and
           downstram shock regions
       ---------------------------------------------------- */
  
#if PHYSICS == MHD 
      double nunit[3], vshk, vn1, vn2, bn1, bn2, beta1, beta2;
      double Bmag1, Bmag2, cos1, cos2, eps_max, AccEff;
      double r, pow_indx, J1, J2;
      #if PARTICLES_LP_CONV_SPECTRA == NO
      double eps_min;
      #endif

      /* Compute shock velocity and Normal */
      Particles_LP_ComputeShockNormalSpeed(pl, nunit, &vshk);

      #if PRINT_LP_DEBUG     
      printLog("Normal vector N : %f, %f, %f, Shock Speed : %f\n",
              nunit[0], nunit[1], nunit[2], vshk);
      #endif

      vn1 = DOT_PRODUCT(nunit, pl->Vshk_upst+VX1);
      vn2 = DOT_PRODUCT(nunit, pl->Vshk_dnst+VX1);

    /* --------------------------------------------------
       Compute Angle between B and Shock Normal.
       This is unecessary for Classical MHD case.
       -------------------------------------------------- */

      bn1 = DOT_PRODUCT(nunit, pl->Vshk_upst + BX1);
      bn2 = DOT_PRODUCT(nunit, pl->Vshk_dnst + BX1);
    
      Bmag1 = sqrt(DOT_PRODUCT(pl->Vshk_upst + BX1, pl->Vshk_upst + BX1));
      Bmag2 = sqrt(DOT_PRODUCT(pl->Vshk_dnst + BX1, pl->Vshk_dnst + BX1));
   
      cos1 = bn1/Bmag1;
      cos2 = bn2/Bmag2;

    /* -- Get the Upstream and Downstream Velocity in Rest Frame -- */
    
      beta1 = (vshk - vn1);
      beta2 = (vshk - vn2);
   
      J1 = pl->Vshk_upst[RHO]*beta1;
      J2 = pl->Vshk_dnst[RHO]*beta2;
  
      pl->cmp_ratio = beta1/beta2;
      
      #if WARNING_MESSAGES
      if (pl->cmp_ratio > 4.1){
          printLog("!Particles_Spectra(): Compression Ratio : %12.6e \n",pl->cmp_ratio);
          printLog("!Particles_Spectra(): The Min(RHO): %12.6e, Max(RHO): %12.6e \n",
             pl->Vshk_upst[RHO], pl->Vshk_dnst[RHO]);
      }   
      #endif
 
      if (pl->cmp_ratio > 1.15){
        r = pl->cmp_ratio;
        pow_indx = 3.0*r/(r - 1.0);
        AccEff = 1.0;
        eps_max = Particles_LP_GetEmaxAtShock(pl, &probe, AccEff,grid);

        #if PARTICLES_LP_CONV_SPECTRA == NO
        eps_min = Particles_LP_GetEminAtShock(pl, &probe, eps_max, pow_indx);
        #endif

        #if PRINT_LP_DEBUG
        printLog("Compression : %le q = [%f], Jl = %f, Jr = %f\n",
              r, pow_indx, J1, J2);
        printLog("Emax : %le, Nmicro : %f\n", eps_max, pl->nmicro);
        printLog("--------------------------------------------------------------------\n");
        #endif

        if (pl->cmp_ratio <= 4.0){
         #if PARTICLES_LP_CONV_SPECTRA
         Particles_LP_UpdateUpstreamSpectra(pl, grid, pow_indx, eps_max,
                                            TotpartSHK[kp][jp][ip],
                                            TotpartE[kp][jp][ip],
                                            TotpartN[kp][jp][ip]);
         #else
         Particles_LP_UpdateUpstreamSpectra(pl, pow_indx, eps_min, eps_max);
         #endif
         
        }else{
          pow_indx = 2.23+2.0; /*Fix the electron power law slope to 2.23 */
          eps_max = Particles_LP_GetEmaxAtShock(pl, &probe, AccEff, grid);
          #if PARTICLES_LP_CONV_SPECTRA == NO
          eps_min = Particles_LP_GetEminAtShock(pl, &probe, eps_max, pow_indx);
          #endif

          #if PARTICLES_LP_CONV_SPECTRA
          Particles_LP_UpdateUpstreamSpectra(pl, grid, pow_indx, eps_max,
                                             TotpartSHK[kp][jp][ip],
                                             TotpartE[kp][jp][ip],
                                             TotpartN[kp][jp][ip]);
          #else
          Particles_LP_UpdateUpstreamSpectra(pl, pow_indx, eps_min, eps_max);
          #endif
        }
        pl->color[0] = pl->cmp_ratio;
        pl->color[1] = vshk;
        pl->color[2] = g_time; 
      }
#endif /*  PHYSICS == MHD */

    /* ----------------------------------------------------
       2e. Relativistic MHD case.
           Here '1' and '2' label the upstream and
           downstram shock regions
       ---------------------------------------------------- */

#if PHYSICS == RMHD
      double beta1, beta2, gs, J1, J2;
      double nunit[3], ntrans[3], vshk, vnormal, n4unit[4],
             n4unit_rest[4], n4unit_ni[4];
      double mag_vu_t, mag_nu, vu_t[NVAR], lf1, lf2;
      double u4vel1[4], u4vel2[4], u4vel_rest1[4], u4vel_rest2[4];
      double b4vel1[4], b4vel2[4], b4vel_rest1[4], b4vel_rest2[4];
      double u4vel_ni1[4], u4vel_ni2[4], tdotn;
      double b4vel_ni1[4], b4vel_ni2[4];
      double BNI_mag1, BNI_dotn1, BNI_mag2, BNI_dotn2, term1, term2;
      double eps_max,eps_min, AccEff, r, qNR, q1,q2, cos1, cos2;

      /* Compute shock velocity and normal.*/
      Particles_LP_ComputeShockNormalSpeed(pl, nunit, &vshk);
        
      #if PRINT_LP_DEBUG      
      printLog("Normal vector N : %f, %f, %f ",nunit[0], nunit[1], nunit[2]);
      printLog("Shock Speed : %f\n", vshk);
      #endif
    
      gs = 1./sqrt(1.0 - vshk*vshk);
  
      beta1 = DOT_PRODUCT(pl->Vshk_upst  + VX1, nunit);
      beta2 = DOT_PRODUCT(pl->Vshk_dnst + VX1, nunit);
      
      lf1 = 1.0/sqrt(1.0 - beta1*beta1);
      lf2 = 1.0/sqrt(1.0 - beta2*beta2);
      
      J1 = pl->Vshk_upst[RHO]* gs*lf1*(vshk - beta1);
      J2 = pl->Vshk_dnst[RHO]*gs*lf2*(vshk - beta2);
      
      #if PRINT_LP_DEBUG      
      printLog("In Lab Frame -- Left J : %12.5e  Right J : %12.5e \n", J1, J2);
      printLog("Lor Factors  -- Left   : %f,     Right   : %f\n", lf1, lf2);
      #endif      
    
    /* For Downstream  */
      Particles_LP_Get_4vel(pl->Vshk_dnst, &lf2, u4vel2); /* lf is determined here and used for B. */
      ApplyLorentzBoost(vshk, nunit, u4vel2, u4vel_rest2);
      
      Particles_LP_Get_4mag(pl->Vshk_dnst, lf2, b4vel2);
      ApplyLorentzBoost(vshk, nunit, b4vel2, b4vel_rest2);
      
      Particles_LP_Get_3vel(u4vel_rest2, &lf2, pl->Vshk_dnst); /* lf is determined here and used for B. */
      Particles_LP_Get_3mag(b4vel_rest2, lf2, pl->Vshk_dnst);
      
      #if PRINT_LP_DEBUG      
      printLog("Downstream V Boost 1 : %f, %f, %f\n",
            pl->Vshk_dnst[VX1], pl->Vshk_dnst[VX2], pl->Vshk_dnst[VX3]);
      printLog("Downstream B Boost 1 : %f, %f, %f\n",
            pl->Vshk_dnst[BX1], pl->Vshk_dnst[BX2], pl->Vshk_dnst[BX3]);
      #endif
      
    /* For Upstream */
      Particles_LP_Get_4vel(pl->Vshk_upst, &lf1, u4vel1);  /* lf is determined here and used for B. */
      ApplyLorentzBoost(vshk, nunit, u4vel1, u4vel_rest1);
      
      Particles_LP_Get_4mag(pl->Vshk_upst, lf1, b4vel1);
      ApplyLorentzBoost(vshk, nunit, b4vel1, b4vel_rest1);
      
      Particles_LP_Get_3vel(u4vel_rest1, &lf1, pl->Vshk_upst); /* lf is determined here and used for B. */
      Particles_LP_Get_3mag(b4vel_rest1, lf1, pl->Vshk_upst);
      
      #if PRINT_LP_DEBUG      
      printLog("Upstream V Boost 1 : %f, %f, %f\n",
             pl->Vshk_upst[VX1], pl->Vshk_upst[VX2], pl->Vshk_upst[VX3]);
      printLog("Upstream B Boost 1 : %f, %f, %f\n",
             pl->Vshk_upst[BX1], pl->Vshk_upst[BX2], pl->Vshk_upst[BX3]);
      #endif
        
      gs = 1.0/sqrt(1.0 - vshk*vshk);
      n4unit[0] = gs*vshk;
      n4unit[1] = gs*nunit[0];
      n4unit[2] = gs*nunit[1];
      n4unit[3] = gs*nunit[2];
        
    /* Unit Vector in Boost 1 Frame */
      ApplyLorentzBoost(vshk, nunit, n4unit, n4unit_rest);
      
      nunit[0] = n4unit_rest[1]/gs;
      nunit[1] = n4unit_rest[2]/gs;
      nunit[2] = n4unit_rest[3]/gs;
      
      mag_nu = DOT_PRODUCT(nunit, nunit);
      scrh = 1.0/sqrt(mag_nu);
      for(e = 0; e < 3; e++) nunit[e] *= scrh;
    
      #if PRINT_LP_DEBUG      
      printLog("Normal Vector N Boost 1: %f, %f, %f\n",nunit[0], nunit[1], nunit[2]);
      #endif      
        
    /* Compute magnitude and direction of transverse velocity in Upstream */
      vnormal = DOT_PRODUCT(pl->Vshk_upst+VX1, nunit);
        
      vu_t[VX1] = pl->Vshk_upst[VX1] - vnormal*nunit[0];
      vu_t[VX2] = pl->Vshk_upst[VX2] - vnormal*nunit[1];
      vu_t[VX3] = pl->Vshk_upst[VX3] - vnormal*nunit[2];
          
      mag_vu_t = DOT_PRODUCT(vu_t + VX1, vu_t + VX1);
      mag_vu_t = sqrt(mag_vu_t);
    
      ntrans[0] = vu_t[VX1]/mag_vu_t;
      ntrans[1] = vu_t[VX2]/mag_vu_t;
      ntrans[2] = vu_t[VX3]/mag_vu_t;
        
      if (mag_vu_t == 0.0){ /* Trivial Solution for no transverse velocity */
        ntrans[0] = 0.0; 
        ntrans[1] = 0.0; 
        ntrans[2] = 0.0; 
      }
          
      tdotn = ntrans[0]*nunit[0] + ntrans[1]*nunit[1] + ntrans[2]*nunit[2]; 
                
      /*Now boost the frame in direction of ntrans, with vel. mag_vu_t > Boost 2 */
      ApplyLorentzBoost(mag_vu_t, ntrans, u4vel_rest1, u4vel_ni1);   
      Particles_LP_Get_3vel(u4vel_ni1, &lf1, pl->Vshk_upst);
      
      ApplyLorentzBoost(mag_vu_t, ntrans, b4vel_rest1, b4vel_ni1);   
      Particles_LP_Get_3mag(b4vel_ni1, lf1, pl->Vshk_upst);
      
      ApplyLorentzBoost(mag_vu_t, ntrans, u4vel_rest2, u4vel_ni2);   
      Particles_LP_Get_3vel(u4vel_ni2,&lf2, pl->Vshk_dnst);
      
      ApplyLorentzBoost(mag_vu_t, ntrans, b4vel_rest2, b4vel_ni2);   
      Particles_LP_Get_3mag(b4vel_ni2, lf2, pl->Vshk_dnst);
    
      // Unit Vector in Boost 1 Frame 
      ApplyLorentzBoost(mag_vu_t, ntrans, n4unit_rest, n4unit_ni);
          
      nunit[0] = n4unit_ni[1];
      nunit[1] = n4unit_ni[2];
      nunit[2] = n4unit_ni[3];
          
      mag_nu = DOT_PRODUCT(nunit, nunit);
      for(e = 0; e < 3; e++) nunit[e] /= sqrt(mag_nu);
          
      #if PRINT_LP_DEBUG
      printLog("Normal Vector N Boost 2: %f, %f, %f\n",nunit[0], nunit[1], nunit[2]);
      #endif
      BNI_mag1  = DOT_PRODUCT(pl->Vshk_upst+BX1, pl->Vshk_upst+BX1);
      BNI_dotn1 = DOT_PRODUCT(pl->Vshk_upst+BX1, nunit);
      
      cos1 = BNI_dotn1/sqrt(BNI_mag1);
      
      #if PRINT_LP_DEBUG
      printLog("Left cos Angle : %lf and in degree : %lf\n",
             cos1, (180.0/CONST_PI)*acos(cos1));
      #endif
        
      BNI_mag2  = DOT_PRODUCT(pl->Vshk_dnst+BX1, pl->Vshk_dnst+BX1);
      BNI_dotn2 = DOT_PRODUCT(pl->Vshk_dnst+BX1, nunit);
        
      cos2 = BNI_dotn2/sqrt(BNI_mag2);
        
      #if PRINT_LP_DEBUG
      printLog("Right cos Angle : %lf and in degree : %lf\n",
             cos2, (180.0/CONST_PI)*acos(cos2));
      #endif
            
      /* -- Estimate Compression Ratio and Beta_U and Beta_D (upstream) -- */
      beta1 = DOT_PRODUCT(pl->Vshk_upst+VX1, nunit);
      lf1   = 1./sqrt(1.0 - beta1*beta1);
      J1    = pl->Vshk_upst[RHO]*lf1*beta1;
          
      /* -- Estimate Compression Ratio and Beta_U and Beta_D (downstream) -- */
      beta2 = DOT_PRODUCT(pl->Vshk_dnst+VX1, nunit);
      lf2   = 1./sqrt(1.0 - beta2*beta2);
      J2    = pl->Vshk_dnst[RHO]*lf2*beta2;
          
      #if PRINT_LP_DEBUG
      printLog("Lorentz Factors NIF > Upstream : %le, Downstrean > %le, Densities > Upstream : %le, Downstream : %le\n",
            lf2, lf1, pl->Vshk_dnst[RHO], pl->Vshk_upst[RHO]);
      #endif    

      pl->cmp_ratio = beta1/beta2; /* The compression is ratio of Lab Densities
                                    * in Shock Rest Frame. */
        
      if (pl->cmp_ratio > 4.1){
         WARNING(
           printLog("! Particles_Spectra(): Compression Ratio : %12.6e large than maximum allowed\n",
                       pl->cmp_ratio));
      } 
    
      if (pl->cmp_ratio > 1.15){
        r = pl->cmp_ratio;
         
        qNR = 3.0*r/(r - 1.);
        q1 = ((1.0 - 2.0*r)/(r - 1.))*beta2*beta2;
        q2 = (9./20.0)*(r + 1)/(r*(r-1.))*(eta_plus*eta_plus*beta1*beta1);
        
        if(cos2*eta_plus < 1.0){
          pow_indx = qNR + q2; /* Quasi Perp */
        }else{
          pow_indx = qNR + q1; /* Quasi Para */
        }

        #if PRINT_LP_DEBUG
        printLog("Particle : [%d], Compression : %le; ShkSpeed : %le; \
               qval =  [%f, %f, %f], J1 = %12.5e; J2 = %12.5e\n",
               pl->id, r, vshk, q1, q2, pow_indx,J1, J2);
        #endif

        scrh    = 1.0/(1.0 + eta_plus*eta_plus);
        AccEff  = (eta_plus*r)/(beta1*beta1*(r-1));
        term1   =   cos1*cos1*(1.0 - scrh) + scrh;
        term2   = r*(BNI_mag1/BNI_mag2)*term1;
        AccEff *= (term1 + term2);
        
        eps_max = Particles_LP_GetEmaxAtShock(pl, &probe, AccEff, grid);
        #if PARTICLES_LP_CONV_SPECTRA == NO
        eps_min = Particles_LP_GetEminAtShock(pl, &probe, eps_max, pow_indx);
        #endif        

        #if PRINT_LP_DEBUG
        printLog("NEW WAY Emax : %le; Nmic : %f, AccEff : %f\n",
               eps_max, pl->nmicro, AccEff);
        printLog("---------------------------------------------------------------\n");
        #endif     
    
        if (pl->cmp_ratio <= 4.0){
          #if PARTICLES_LP_CONV_SPECTRA
          Particles_LP_UpdateUpstreamSpectra(pl, grid, pow_indx, eps_max,
                                             TotpartSHK[kp][jp][ip],
                                             TotpartE[kp][jp][ip],
                                             TotpartN[kp][jp][ip]);
          #else
          Particles_LP_UpdateUpstreamSpectra(pl, pow_indx, eps_min, eps_max);
          #endif
        }else{
          pow_indx = 2.23+2.0; /*Fix the electron power law slope to 2.23 */
          eps_max = Particles_LP_GetEmaxAtShock(pl, &probe, AccEff, grid);
          #if PARTICLES_LP_CONV_SPECTRA == NO
          eps_min = Particles_LP_GetEminAtShock(pl, &probe, eps_max, pow_indx);
          #endif 
          #if PARTICLES_LP_CONV_SPECTRA
          Particles_LP_UpdateUpstreamSpectra(pl, grid, pow_indx, eps_max,
                                             TotpartSHK[kp][jp][ip],
                                             TotpartE[kp][jp][ip],
                                             TotpartN[kp][jp][ip]);
          #else
          Particles_LP_UpdateUpstreamSpectra(pl, pow_indx, eps_min, eps_max);
          #endif
        }
        pl->color[0] = pl->cmp_ratio;
        pl->color[1] = vshk;
        pl->color[2] = g_time; 
      }
      #endif /* PHYSICS == RMHD */ 

    /* ----------------------------------------------------
       2f. Resetting Compression, rho_min and rho_max when
           particle is Out of Shock
       ---------------------------------------------------- */
   
      pl->cmp_ratio      =  1.0; 
      pl->Vshk_upst[RHO] = -1.0;
      pl->Vshk_dnst[RHO] = -1.0;
      pl->shk_gradp      = -1.0;
    
    }else{

    /* ----------------------------------------------------
       2g. Particle has never enetered shock: analytic update
           of spectral energy and particle density & compute
           emissivity
       ---------------------------------------------------- */

      if(isnan(a_tau) || isnan(b_tau)){
        printLog("! Particles_LP_Spectra(): NaN in Spectral energy\n");
        QUIT_PLUTO(1);
      }

      for(e = 0; e <= PARTICLES_LP_NEBINS; e++){          
        pl->eng[e] *= exp(-a_tau)/(1.0 + b_tau*pl->eng[e]);
      }
    }
  } /* end PARTICLES_LOOP() */

}

#if PHYSICS == MHD || PHYSICS == RMHD

/* ********************************************************************* */
void Particles_LP_Get_4vel(double *v3, double *lf, double *u4)
/*!
 * Compute Four velocity from three velocity.
 * 
 * \param [in]  v3     1D Array of primitive variables.
 * \param [out] lf     Lorentz factor. 
 * \param [out] u4     Output four velocity vector.
 *
 *********************************************************************** */
{
  double Utot2;
  
  Utot2 = v3[VX1]*v3[VX1] + v3[VX2]*v3[VX2] + v3[VX3]*v3[VX3]; 
  *lf = 1./sqrt(1.0 - Utot2);  
  u4[0] = *lf;
  u4[1] = u4[0]*v3[VX1];
  u4[2] = u4[0]*v3[VX2];
  u4[3] = u4[0]*v3[VX3];
}

/* ********************************************************************* */
void Particles_LP_Get_4mag(double *v3, double lf, double *b4)
/*
 * 
 * Computes the four magnetic field from three components of 
 * magnetic field vector. 
 * 
 * \param [in]  v3     1D Array of primitive variables.
 * \param [in]  lf     Lorentz factor. 
 * \param [out] b4     Output four magnetic field vector.
 *
 *********************************************************************** */
{
  double UdotB;

  UdotB = v3[VX1]*v3[BX1] + v3[VX2]*v3[BX2] + v3[VX3]*v3[BX3]; 
  b4[0] = lf*(UdotB);
  b4[1] = v3[BX1]/lf + b4[0]*v3[VX1];
  b4[2] = v3[BX2]/lf + b4[0]*v3[VX2];
  b4[3] = v3[BX3]/lf + b4[0]*v3[VX3];
}

/* ********************************************************** */
void Particles_LP_Get_3vel(double *u4, double *lf, double *v3)
/*
 *
 * Computes three velocity from four velocity.
 * 
 * \param [in]   u4     Four velocity vector.
 * \param [out]  lf     Lorentz factor. 
 * \param [out]  v3     1D primitive vector with 3 Velocities.
 *
 *********************************************************** */
{
  double Utot2;
  Utot2 = u4[1]*u4[1] + u4[2]*u4[2] + u4[3]*u4[3]; 
  *lf = sqrt(1.0 + Utot2);
  v3[VX1] = u4[1]/(*lf);
  v3[VX2] = u4[2]/(*lf);
  v3[VX3] = u4[3]/(*lf);
}

/* ********************************************************************* */
void Particles_LP_Get_3mag(double *b4, double lf, double *v3)
/*!
 *
 * Computes the three components of magnetic field vector. 
 * from magnetic field four vector.
 * 
 * \param [in]  b4   Output four magnetic field vector. 
 * \param [in]  lf   Lorentz factor. 
 * \param [out] v3   1D Primitive vector with Magnetic field.
 *
 *********************************************************************** */
{
  double UdotB;
  UdotB = b4[0]/lf;

  v3[BX1] = b4[1]*lf - lf*lf*UdotB*v3[VX1];
  v3[BX2] = b4[2]*lf - lf*lf*UdotB*v3[VX2];
  v3[BX3] = b4[3]*lf - lf*lf*UdotB*v3[VX3];
}
#endif

/* ********************************************************************* */
void ApplyLorentzBoost(double vboost, double *nboost, double *unpf, double *pf)
/*!
 * Lorentz transformation from one frame to other. 
 *
 * \param [in]  vboost     Velocity of the Boost 
 * \param [in]  nboost     1D Directional Vector of the boost.
 * \param [in]  unpf       Four vector of the quantity 
 *                         that needs to be transformed 
 * \param [out] pf         Four vector of the quantity in the 
 *                         transformed frame.
 *
 *********************************************************************** */
{
  double gs;
  gs = 1.0/sqrt(1.0 - vboost*vboost);
  
  pf[0] = gs*unpf[0] - vboost*gs*nboost[0]*unpf[1]
                     - vboost*gs*nboost[1]*unpf[2]
                     - vboost*gs*nboost[2]*unpf[3];
  
  pf[1] = - gs*vboost*nboost[0]*unpf[0]
          + (1.0 + (gs - 1.)*nboost[0]*nboost[0])*unpf[1]
          + (gs-1.0)*nboost[0]*nboost[1]*unpf[2]
          + (gs-1.0)*nboost[0]*nboost[2]*unpf[3];
  
  pf[2] = - gs*vboost*nboost[1]*unpf[0]
          + (gs - 1.)*nboost[1]*nboost[0]*unpf[1]
          + (1.0 + (gs-1.0)*nboost[1]*nboost[1])*unpf[2]
          + (gs-1.0)*nboost[1]*nboost[2]*unpf[3];
  
  pf[3] = - gs*vboost*nboost[2]*unpf[0]
          + (gs - 1.)*nboost[2]*nboost[0]*unpf[1]
          + (gs-1.0)*nboost[2]*nboost[1]*unpf[2]
          + (1.0 + (gs-1.0)*nboost[2]*nboost[2])*unpf[3];
}

#endif /* PARTICLES_LP_SPECTRA == YES */
