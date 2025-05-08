/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Shock-related function for LP spectra update.
 
 \authors B. Vaidya   (bvaidya@iiti.ac.in)\n
          A. Mignone  (mignone@to.infn.it)\n
          D. Mukherjee (dipanjan.mukherjee@unito.it)
          
 \date    July 3, 2019
 */
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#if PARTICLES_LP_SPECTRA == YES

static int    locate_spec(double *, double, int, int, int);
static double RegridSpec(double *, double *, double, double, int, int); 

#ifndef MU_AVG
 #define  MU_AVG 0.6
#endif

/* ********************************************************************* */
void Particles_LP_SampleShock(Particle *pl, particleProbe *probe, Grid *grid)
/*!
 * Compute upstream and downstream fluid quantites as the particles
 * crosses the shock. The density and velocity values are required for
 * estimating the shock normal and shock speed and finally therefore 
 * the compression ratio.
 *
 * \param [in]      d        Pointer to the data structure.
 * \param [in/out]  pl       Pointer to the Particle structure.
 * \param [in]      grid     Pointer to the grid structure.
 *
 *********************************************************************** */
{
  int nv;

/* Just entered the shock */
  if (pl->Vshk_upst[RHO] < 0.0){
    NFLX_LOOP(nv) pl->Vshk_upst[nv] = pl->Vshk_dnst[nv] = probe->vg[nv];
  }else{ /* Travelling across the shock */

  /* ----------------------------------
     Upstream Values
     ---------------------------------- */

    if (probe->vg[PRS] < pl->Vshk_upst[PRS]){
      NFLX_LOOP(nv) pl->Vshk_upst[nv] = probe->vg[nv];
    }

  /* ----------------------------------
     Downstream Values
     ---------------------------------- */

    if (probe->vg[PRS] > pl->Vshk_dnst[PRS]){
      NFLX_LOOP(nv) pl->Vshk_dnst[nv] = probe->vg[nv];
    }
  }
}


/* ********************************************************************* */
double Particles_LP_GetEmaxAtShock(Particle *pl, particleProbe *probe,
                                   double AccEff, Grid *grid)
/*!
 * Compute the maximum energy of the injected energy spectrum that
 * needs to be updated when the  macro-particle crosses the shock.
 * See Mimica 2009 & Fromm 2016.
 *
 * \param [in] pl         Pointer to the Particle Structure.
 * \param [in] AccEff     Acceleration Efficiency depends on Free Turbulence 
 *                        Parameter
 * \return Maximum energy [in code units] of the updated spectrum
 *
 *********************************************************************** */
{
  int    ip = pl->cell[IDIR];
  int    jp = pl->cell[JDIR];
  int    kp = pl->cell[KDIR];

  double Gemax, Emax, Emax_Acc, Num, Den, Bmag, qe;
  double Emax_cutoff1, delta_rL;
  double *dx = grid->dx[IDIR];
  double *dy = grid->dx[JDIR];
  double *dz = grid->dx[KDIR];
  double me2 = CONST_me*CONST_me;
  double c2  = CONST_c*CONST_c;
  double c4  = c2*c2;
  double *B  = probe->vg + BX1;

  qe    = CONST_e; /* Charge of electron in cgs */
  Bmag  = sqrt( DOT_PRODUCT(B, B) );
  
  Num   = 9.0*c4*me2;
  Den   = 8.0*CONST_PI*Bmag*UNIT_MAGFIELD*AccEff*(qe*qe*qe);
  Gemax = sqrt(Num/Den);
  Emax_Acc  = Gemax*CONST_me*c2;
    
  /* Cutoff is added to ensure that larmour radius dont cross grid size */
  delta_rL = MIN(dx[ip], dy[jp]);
  delta_rL = MIN(dz[kp], delta_rL);
  delta_rL *= 0.5;
    
  Emax_cutoff1 = delta_rL*UNIT_LENGTH*qe*Bmag*UNIT_MAGFIELD; /* in cgs. */
  Emax = MIN(Emax_cutoff1, Emax_Acc);

  return Emax/PARTICLES_LP_SPEC_ENERGY;
}

/* ********************************************************************* */
void Particles_LP_ComputeShockNormalSpeed(Particle *pl, double *nhat, double *vshk)
/*!
 * Compute Shock speed and Normal Unit Vector using the Coplanarity
 * theorem (See. Schwartz 1998 Chapter on Shocks).
 *
 * \param [in]  pl    Pointer to the Particle Structure.
 * \param [out] nhat  1D Vector for the Shock Normal.
 * \param [out] vshk  Shock Speed.
 *
 *********************************************************************** */
{
  int dir;
  double magn, LorG_Left, LorG_Right;
  double VjumpVec[3], BleftcrVj[3], diffB[3];
  double nunit1[3], u4_dum[4];  

#if PHYSICS == RMHD
  #if EOS == IDEAL
 //gmmr = (g_gamma)/(g_gamma - 1.0);
 //h_Left  = 1.0 + gmmr*(pl->Vshk_upst[PRS]/pl->Vshk_upst[RHO]);
 //h_Right = 1.0 + gmmr*(pl->Vshk_dnst[PRS]/pl->Vshk_dnst[RHO]);
  #elif EOS == TAUB
  //scrh = (pl->Vshk_upst[PRS]/pl->Vshk_upst[RHO]);
  //h_Left = 2.5*scrh + sqrt(2.25*scrh*scrh + 1.);
  //scrh = (pl->Vshk_dnst[PRS]/pl->Vshk_dnst[RHO]);
  //h_Right = 2.5*scrh + sqrt(2.25*scrh*scrh + 1.0);
  #endif
  Particles_LP_Get_4vel(pl->Vshk_upst, &LorG_Left,  u4_dum);
  Particles_LP_Get_4vel(pl->Vshk_dnst, &LorG_Right, u4_dum);
#endif  
     
  VjumpVec[IDIR] = pl->Vshk_dnst[VX1] - pl->Vshk_upst[VX1];
  VjumpVec[JDIR] = pl->Vshk_dnst[VX2] - pl->Vshk_upst[VX2];
  VjumpVec[KDIR] = pl->Vshk_dnst[VX3] - pl->Vshk_upst[VX3];
  
/* --------------------------------------------------------
   1. Compute shock normal (nhat)
   -------------------------------------------------------- */

#if (PHYSICS == MHD) || (PHYSICS == RMHD)
  diffB[IDIR] = pl->Vshk_dnst[BX1] - pl->Vshk_upst[BX1];
  diffB[JDIR] = pl->Vshk_dnst[BX2] - pl->Vshk_upst[BX2];
  diffB[KDIR] = pl->Vshk_dnst[BX3] - pl->Vshk_upst[BX3];

/*  EXPAND(BdcrBu[IDIR] = pl->Vshk_upst[BX2]*pl->Vshk_dnst[BX3] - pl->Vshk_upst[BX3]*pl->Vshk_dnst[BX2]; ,
         BdcrBu[JDIR] = pl->Vshk_upst[BX3]*pl->Vshk_dnst[BX1] - pl->Vshk_upst[BX1]*pl->Vshk_dnst[BX3]; , 
         BdcrBu[KDIR] = pl->Vshk_upst[BX1]*pl->Vshk_dnst[BX2] - pl->Vshk_upst[BX2]*pl->Vshk_dnst[BX1]; )
*/
    
  BleftcrVj[IDIR] = pl->Vshk_upst[BX2]*VjumpVec[KDIR] - pl->Vshk_upst[BX3]*VjumpVec[JDIR];
  BleftcrVj[JDIR] = pl->Vshk_upst[BX3]*VjumpVec[IDIR] - pl->Vshk_upst[BX1]*VjumpVec[KDIR];
  BleftcrVj[KDIR] = pl->Vshk_upst[BX1]*VjumpVec[JDIR] - pl->Vshk_upst[BX2]*VjumpVec[IDIR];
    
/*  EXPAND(BrightcrVj[IDIR] = pl->Vshk_dnst[BX2]*VjumpVec[KDIR] - pl->Vshk_dnst[BX3]*VjumpVec[JDIR]; , 
         BrightcrVj[JDIR] = pl->Vshk_dnst[BX3]*VjumpVec[IDIR] - pl->Vshk_dnst[BX1]*VjumpVec[KDIR]; , 
         BrightcrVj[KDIR] = pl->Vshk_dnst[BX1]*VjumpVec[JDIR] - pl->Vshk_dnst[BX2]*VjumpVec[IDIR]; )
*/
    
  /* 
  EXPAND(nunit1[IDIR] = BdcrBu[JDIR]*diffB[KDIR] -  diffB[JDIR]*BdcrBu[KDIR]; , 
         nunit1[JDIR] = BdcrBu[KDIR]*diffB[IDIR] -  diffB[KDIR]*BdcrBu[IDIR]; , 
         nunit1[KDIR] = BdcrBu[IDIR]*diffB[JDIR] -  diffB[IDIR]*BdcrBu[JDIR]; );
  */

  nunit1[IDIR] = BleftcrVj[JDIR]*diffB[KDIR] - diffB[JDIR]*BleftcrVj[KDIR];
  nunit1[JDIR] = BleftcrVj[KDIR]*diffB[IDIR] - diffB[KDIR]*BleftcrVj[IDIR];
  nunit1[KDIR] = BleftcrVj[IDIR]*diffB[JDIR] - diffB[IDIR]*BleftcrVj[JDIR];

  magn = DOT_PRODUCT(nunit1, nunit1);
  magn = sqrt(magn);
  
//   for(dir=0;dir<3;dir++) nhat[dir] = nunit1[dir]/magn;
   
  if (magn == 0.0){
    /* Use Approximate value for shock normal Eq. 10.18 from Schwartz 2001 */
    /* this if for thetaBn = 0.0 or 90.0 */
    double magn_approx;
    nunit1[IDIR]  = VjumpVec[IDIR]/fabs(VjumpVec[IDIR]);
    nunit1[JDIR]  = VjumpVec[JDIR]/fabs(VjumpVec[JDIR]);
    nunit1[KDIR]  = VjumpVec[KDIR]/fabs(VjumpVec[KDIR]);
      
    if (VjumpVec[IDIR] == 0.0) nunit1[IDIR] = 0.0;
    if (VjumpVec[JDIR] == 0.0) nunit1[JDIR] = 0.0;
    if (VjumpVec[KDIR] == 0.0) nunit1[KDIR] = 0.0;

    magn_approx = DOT_PRODUCT(nunit1, nunit1);
    magn_approx = sqrt(magn_approx);

    if(magn_approx == 0){
     printLog("!ComputeShockNormalSpeed(): magn is 0\n");
        printLog("abort!\n");
    	QUIT_PLUTO(1);
    }else{
      magn = magn_approx;
    }
  }
  
  for(dir=0;dir<3;dir++) nhat[dir] = nunit1[dir]/magn;
  
#endif /* (PHYSICS == MHD) || (PHYSICS == RMHD) */

/* --------------------------------------------------------
   2. Compute shock speed (*vshk)
   -------------------------------------------------------- */

#if PHYSICS == MHD
  *vshk =  (pl->Vshk_dnst[RHO]*pl->Vshk_dnst[VX1] - pl->Vshk_upst[RHO]*pl->Vshk_upst[VX1])*nhat[IDIR]
         + (pl->Vshk_dnst[RHO]*pl->Vshk_dnst[VX2] - pl->Vshk_upst[RHO]*pl->Vshk_upst[VX2])*nhat[JDIR]
         + (pl->Vshk_dnst[RHO]*pl->Vshk_dnst[VX3] - pl->Vshk_upst[RHO]*pl->Vshk_upst[VX3])*nhat[KDIR];

  *vshk /= (pl->Vshk_dnst[RHO] - pl->Vshk_upst[RHO]);
   
  if (pl->Vshk_dnst[RHO] == pl->Vshk_upst[RHO]){
    printLog("!ComputeShockNormalSpeed(): Denominator of Vshk is 0\n");
    printLog("abort\n");
    QUIT_PLUTO(1);
  } 
 
  if ((*vshk) != (*vshk)){
    printLog("!ComputeShockNormalSpeed():  NaN in Shock Speed for particle - ID %d, Color %f, Denominator %12.6e\n", pl->id, pl->color[0],pl->Vshk_dnst[RHO] - pl->Vshk_upst[RHO]);
    printLog ("abort!\n");
    QUIT_PLUTO(1);
  }
#endif
   
#if PHYSICS == RMHD
   *vshk =  (pl->Vshk_dnst[RHO]*LorG_Right*pl->Vshk_dnst[VX1] - pl->Vshk_upst[RHO]*LorG_Left*pl->Vshk_upst[VX1])*nhat[IDIR]
          + (pl->Vshk_dnst[RHO]*LorG_Right*pl->Vshk_dnst[VX2] - pl->Vshk_upst[RHO]*LorG_Left*pl->Vshk_upst[VX2])*nhat[JDIR]
          + (pl->Vshk_dnst[RHO]*LorG_Right*pl->Vshk_dnst[VX3] - pl->Vshk_upst[RHO]*LorG_Left*pl->Vshk_upst[VX3])*nhat[KDIR];
   
   *vshk /= (pl->Vshk_dnst[RHO]*LorG_Right - LorG_Left*pl->Vshk_upst[RHO]);

   if ((*vshk) != (*vshk)){
     printLog("!ComputeShockNormalSpeed: NaN in Shock Speed for particle : ID %d, Color %f,LorG_Right %12.6e LorG_Left %12.6e, Denominator %12.6e\n", pl->id, pl->color[0], LorG_Right, LorG_Left, (pl->Vshk_dnst[RHO]*LorG_Right - LorG_Left*pl->Vshk_upst[RHO]));
     printLog("abort\n");
     *vshk = sqrt(1.0 - 1./(LorG_Right*LorG_Right));
     QUIT_PLUTO(1);
   }
#endif
}

#if PARTICLES_LP_CONV_SPECTRA == YES
/* ********************************************************************* */
void Particles_LP_UpdateUpstreamSpectra(Particle* pl, Grid *grid,
                                        double q, double eng_max, 
                                        long int TotpartSHK, double TotpartE,
                                        double TotpartN)
/*!
 * Updates the particle spectra as the particle pl passes through the shock.
 * The energy grid is reset and the distribution becomes a
 * predefined power-law.
 * We initialize \f$ \chi \f$ to be the volume average:
 * \f[
 *     \chi = CE^{-p}\quad\rightarrow\quad
 *     \av{\chi}_i = \frac{C}{\Delta E_i}
 *                   \int_{E_{i-\HALF}}^{E_{i+\HALF}} E^{-p}\, dE
 *                         =
 *     \left\{\begin{array}{ll}
 *        \DS \frac{C}{\Delta E_i}
 *           \Big(E^{1-p}_{i+\HALF} - E^{1-p}_{i-\HALF}\Big)
 *        & \qquad {\rm for} \quad p \ne 1
 *        \\ \noalign{\medskip}
 *        \DS \frac{C}{\Delta E_i}
 *             \log\left(\frac{E_{i+\HALF}}{E_{i-\HALF}}\right)
 *        & \qquad {\rm for} \quad p = 1
 *     \end{array}\right.
 * \f]
 * The constant \f$ C \f$ is chosen so that the total integral is gives
 * the number of microparticles per unit (fluid) density:
 * \f[
 *   \frac{N_{\rm micro}}{\rho} = \int_{E_{\min}}^{E_{\max}} \chi\, dE = \sum_i \Delta E_i\av{\chi}_i
 *     = C (E_{\max}^{1-p} - E_{\min}^{1-p})
 *     \quad\rightarrow\quad
 *     C = \frac{N_{\rm micro}}{\rho}\frac{1}{E_{\max}^{1-p} - E_{\min}^{1-p}}
 * \f]
 *
 *  * Note: spectra array: (0, nel-1), size: nel
 *          energy array : (0, nel),   size: nel+1  
 *
 * For locate_spec, if guess value of lower bound is ilg,
 * guess upper bound is ilg+10 or nel, whichever is lower. 
 * Locate then searches within (ilg, ilg+10) or (ilg, nel).
 * The choice of 10 cells is arbitrary. 
 * Smaller range gives faster convergence for locate.
 * 10 should be sufficient for typical applications.
 *
 * \param [in]  pl       Pointer to the Particle structure.
 * \param [in]  q        Electron spectral momentum index : p^{-q}
 * \param [in]  eng_max  Maximum energy of the updated spectra.
 * 
 * \param [in]  TotpartSHK Total number of shocked particles to be updated.
 * \param [in]  TotpartE   Total energy density of unshocked cosmic ray electrons in cell
 *                         Gives energy density of existing particles. 
 * \param [in]  TotpartN   Total number density of unshocked cosmic ray electrons in cell 
 *                         Gives number density of existing particles.
 **************************************************************************************** */
{
  int    i, j, il, ih;
  double alpha1 = q-2.0, dlnE;
  double Eout_l, Eout_h, emid, eemid, scrh;
  double sumChiNew, sumEngNew, sumEngOld, normChi;
  double intEng, Th, diffE, diffN, eng_min;
  double fluid_fracn;
  static double *chi_old, *eng_old, *chi_regrid;
  static const double Enorm =  UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY
                              /PARTICLES_LP_SPEC_ENERGY;
  static const double Nnorm = UNIT_DENSITY/(CONST_amu*MU_AVG);

  if (chi_old == NULL){
    chi_old    = ARRAY_1D(PARTICLES_LP_NEBINS,   double);
    eng_old    = ARRAY_1D(PARTICLES_LP_NEBINS+1, double);
    chi_regrid = ARRAY_1D(PARTICLES_LP_NEBINS, double);
  }

  if (alpha1 == 1.0) {
    printLog ("!!! UpdateUpstreamSpectra(): Ouch.. got to take the log....\n");
    QUIT_PLUTO(1);
  }

  #if EOS == IDEAL
  intEng = pl->pressure/(g_gamma -1.);
  #elif EOS == TAUB
  /* scrh_Ieng: Rest mass term.
   * Th: Differs from Mignone & Mckinney 07. Here denominator has c^2.
   * intEng: Internal energy. Uses: \rho h = \rho c^2 + p + \rho e . */
  scrh = pl->density*CONST_c*CONST_c/(UNIT_VELOCITY*UNIT_VELOCITY); 
  Th   = pl->pressure/scrh; 
  intEng = scrh*(1.5*Th - 1. + sqrt(2.25*Th*Th + 1.)); 
  #endif 
  
/* -- Normalise energy to particle units -- */

  intEng *= Enorm; 

/* --------------------------------------------------------
   Quasi-equipartition. nmicro not conserved.
   Divide by total number of particles in cell so that total
   energy of all particles in a cell dont exceed total
   energy in the cell.
   -------------------------------------------------------- */

  if (TotpartSHK == 0){
    printLog("UpdateSpectra: no shocked particles in cell? \n");
    QUIT_PLUTO(1);
  }
  diffE = PARTICLES_LP_NONTH_FRACE*intEng - TotpartE;
  diffE = (diffE < 0.0) ? 0.:diffE;

/* -- Normalise to number density -- */
  fluid_fracn  = pl->density*Nnorm*PARTICLES_LP_NONTH_FRACN;
  diffN = fluid_fracn - TotpartN;
  diffN = (diffN < 0.0) ? 0.:diffN;

/* --------------------------------------------------------
   Check if:
   - shock has increased gamma_max
   - particle energy density is lower than fracE*intEng
   - particle number density is lower than fracN*fluid_dens
   
   Skip update otherwise
   -------------------------------------------------------- */

  if(   (pl->eng[PARTICLES_LP_NEBINS] <= eng_max) 
     && (diffE > 0.0) && (diffN > 0.0) ){   

    il        = 0;
    eng_min   = pl->eng[0];
    dlnE      = log10(eng_max/eng_min)/((double)PARTICLES_LP_NEBINS);
    sumChiNew = 0.0;
    sumEngNew = 0.0;
    sumEngOld = 0.0;

    memcpy ((void *)chi_old, pl->chi, PARTICLES_LP_NEBINS*sizeof(double));  
    memcpy ((void *)eng_old, pl->eng, (PARTICLES_LP_NEBINS+1)*sizeof(double));

    for (i = 0; i < PARTICLES_LP_NEBINS; i++){

    /* ------------------------------------------
       Re-map spectra to new energy array for the
       i-th bin.
       Assign E[i+1] at each i step. E[i] is 
       assigned at previous step.
       ------------------------------------------ */

      pl->eng[i+1] = eng_min*pow(10.0, (i+1)*dlnE);

      Eout_l = pl->eng[i];
      Eout_h = pl->eng[i+1];

      ih = locate_spec(eng_old, Eout_h, PARTICLES_LP_NEBINS+1, il,
                       MIN(PARTICLES_LP_NEBINS, il+20) );
      if (ih == -1) ih = 0;    

    /* -- Remapped chi_old array -- */

      if (   (Eout_l >= eng_old[PARTICLES_LP_NEBINS]) 
          || (Eout_h <= eng_old[0])   ){ /* Out array bin exceeds in array */
        chi_regrid[i] = 0.0;
      } else {
        chi_regrid[i] = RegridSpec(eng_old, chi_old, Eout_l, Eout_h, il, ih);
      }
      
      il = ih;   /* Update il to ih for next bin */

    /* ----------------------------------------------------
       Convolve spectra till bin i and get chi
       ---------------------------------------------------- */

      pl->chi[i] = 0.0;
      emid  = 0.5*(pl->eng[i] + pl->eng[i+1]);
      for (j=0; j<= i; j++){  
        eemid = 0.5*(pl->eng[j] + pl->eng[j+1]);

        scrh        = q*pow((emid/eemid),-q+2.)*chi_regrid[j];
        scrh       *= (pl->eng[j+1] - pl->eng[j])/eemid;
        pl->chi[i] += scrh;
      }

       sumChiNew += pl->chi[i]*(Eout_h - Eout_l);
       sumEngNew += pl->chi[i]*0.5*(Eout_h - Eout_l)*(Eout_h + Eout_l);
    } /* end for (i=..) */

  /* ------------------------------------------------------
     Normalise spectra based on diff:
     
     diffE = fluid intEng*fracE - cosmic ray energy

     S.T. int chi*E*dE = diffE/(N*rho)
     ------------------------------------------------------ */

    normChi  = diffE/(TotpartSHK*pl->density*sumEngNew); 

    if ((sumEngNew != sumEngNew) || (sumEngNew <= 0)){
      printLog("NaN in Convolution. %le \n", sumEngNew);
      QUIT_PLUTO(1);
    }

  /* -- Update nmicro -- */

    pl->nmicro  = sumChiNew*normChi*pl->density; /* Multiply by density to get nmicro */

    diffN /= TotpartSHK;   

  /* ------------------------------------------------------
     If nmicro exceeds diffN threshold, normalise based
     on nmicro
     ------------------------------------------------------- */

    if (pl->nmicro > diffN) {
      pl->nmicro =  diffN;
      normChi = pl->nmicro/(pl->density*sumChiNew); 
    }

    for (i = 0; i < PARTICLES_LP_NEBINS; i++) pl->chi[i] *= normChi;
  } /* end if (pl->eng[PARTICLES_LP_NEBINS] <= eng_max ... */

/* ==== CHECK only -- DO NOT ERASE ==== */
/*
double chi_min = 1.e18, chi_max = -1.e18;
double Emin = 1.e18,    Emax = -1.e18;
for (i = 0; i <  PARTICLES_LP_NEBINS; i++) {
  chi_min = MIN(chi_min, pl->chi[i]);
  chi_max = MAX(chi_max, pl->chi[i]);
}
for (i = 0; i <=  PARTICLES_LP_NEBINS; i++) {
  Emin = MIN(Emin, pl->eng[i]);
  Emax = MAX(Emax, pl->eng[i]);
}
print (">> chi = [%12.6e, %12.6e], eng = [%12.6e, %12.6e]\n",
        chi_min, chi_max, Emin, Emax);
*/
}

/*********************************************************************** */
double RegridSpec(double *Ein, double *inspec, double Eout_l, double Eout_h, int il, int ih)
/*!
 * Re-grid an input spectrum to a new energy bin array, preserving the 
 * total norm: \f[ \int \chi_{\rm old} dE = \int_{\rm new} dE \f]
 *
 * TODO: Present implementation equivalent to a FLAT reconstruction.
 * Update to LINEAR or PPM if needed. To Check.
 *
 * 
 *
 *;        Config 1: (indxh - indxl >= 1)
;
;           indxl               indxh
;in: ---------|---------|---------|----------|----
;out: ------------|--------------------|--------------
;                pout_l              pout_h

         Config 2: outspec[i] = inspec[il]*(pout_h - pout_l)
;
    ;           indxl               
;           indxh               
;in: ---------|---------|---------|----------|----
;out: ----------|-----|------------------------------
;           pout_l   pout_h
;
;         Config 3: outspec[i] = inspec[nel1-1]*(pin[nel1] - pout_l)
;
;           indxl               
;           indxh               
;in: ---------|
;out: -----|-------------|--
;        pout_l        pout_h
;
;         Config 4:  outspec[i] = inspec[0]*(pout_h - pin[0])
;
;               indxl               
;               indxh               
;in:              |----------|----
;out: --------|-------|-------
;           pout_l   pout_h
 *
 ********************************************************************** */
{
 int    indx, nel;
 double delE, Er, El, outspec; 

 nel = PARTICLES_LP_NEBINS;

 delE    = Eout_h - Eout_l;
 outspec = 0.0;
 
 if ((ih - il) >= 1){ /* Config 1 */
    indx = il;
    while(indx != ih){
         Er = Ein[indx+1];
         El = MAX(Eout_l,Ein[indx]);
         outspec += inspec[indx]*(Er - El); 
         indx += 1;
        }
    if (ih == nel) outspec /= delE;
       else {
            outspec += inspec[ih]*(Eout_h - Ein[ih]);
            outspec /= delE;
       }
   } else { /* Config 2,3,4 */
        Er = MIN(Ein[nel],Eout_h);
        El = MAX(Eout_l,Ein[0]);
        outspec = inspec[il]*(Er - El);
        outspec /= delE;
        }

  return outspec;

}
 


/*********************************************************************** */
int locate_spec(double *ar, double val, int nel, int ilg, int ihg)
/*!
 * Search ordered array to locate val in array (spectrum). 
 * Returns index i such that: ar[i] <= val < ar[i+1]
 * If val > ar[nlast-1], return i = nel
 * If val < ar[0],       return i = -1
 *
 * \param [in]  ar   Pointer to input array
 * \param [in]  val  Value to search
 * \param [in]  nel  Length of array 
 * \param [in]  ilg  Guess value of lower bound. Give 0 if not known.  
 * \param [in]  ihg  Guess value of upper bound. Give nel-1 if not known.
 *                   ilg, ihg if given, helps achieve faster convergence. 
 *                       
 *
************************************************************************ */
{
 int il, ih, im;
  
 if (val < ar[0])     return -1;
 if (val >= ar[nel-1]) return nel-1;
 if ((val < ar[ilg]) && (val > ar[0])){
  ilg = 0;
  }
 if ((val > ar[ihg]) && (val < ar[nel-1])) {
   ihg = nel-1;
  }

  il = ilg; ih = ihg;
  while (il != (ih-1)){
       im = (il+ih)/2;
       if (ar[im] <= val) il = im;   
      else ih = im;
 }    
 
 return il;
}


#else /* when PARTICLES_LP_CONV_SPECTRA is NO */
/* ********************************************************************* */
double Particles_LP_GetEminAtShock(Particle *pl, particleProbe *probe,
                                   double Emax, double q)
/*!
 * Compute the minimum energy of the injected energy spectrum that
 * needs to be updated when the  macro-particle crosses the shock.
 * It requires the Emax which has to be computed first.
 *
 * \param [in] pl         Pointer to the Particle Structure.
 * \param [in] Emax       Maximum Energy of the injected spectra.
 * \param [in] q          Electron spectral momentum Index : p^{-q}
 *
 * \b References
 *    - Fromm, Mimica, Perucho A&A, 2016
 *
 * \return Minimum energy [in code units] of the updated spectrum
 *********************************************************************** */
{
    int e;
    double Th, Ushk, h;
    double rhs, s, Gemax, Emin;
    double deltan, deltae;
    
#if PHYSICS == MHD
    Ushk = pl->Vshk_dnst[PRS]/(g_gamma - 1.);
#endif
    
#if PHYSICS == RMHD
    Th = pl->Vshk_dnst[PRS]/pl->Vshk_dnst[RHO];
#if EOS == IDEAL
    h = 1.0 + Th*(g_gamma/(g_gamma - 1.));
#elif EOS == TAUB
    h = 2.5*Th + sqrt(2.25*Th*Th + 1.);
#endif
    Ushk = pl->Vshk_dnst[RHO]*(h-1.) - pl->Vshk_dnst[PRS];
#endif
    
    Particles_LP_IntegrateSpectra(pl, pl->density, &deltae);
    deltan  = pl->nmicro*(UNIT_DENSITY/(MU_AVG*CONST_amu)); /* Convert to number density in cm^-3 */
    deltan += (PARTICLES_LP_NONTH_FRACN*pl->density*UNIT_DENSITY/(MU_AVG*CONST_amu));/*in cm^-3 */
    
    deltae *= PARTICLES_LP_SPEC_ENERGY; /* Already exsisting energy in cgs units */
    deltae += (PARTICLES_LP_NONTH_FRACE*Ushk*UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY); /* Injected energy in cgs units */
    
    rhs = (deltae/deltan);
    
    s = q - 2.0; /* Power on energy */
    
    if (s > 2.0){
        rhs *= (s-2.0)/(s-1.0);
        Emin = rhs; /* in cgs units */
    }else if((s > 1.0) && (s<2.0)){
        Gemax = Emax*PARTICLES_LP_SPEC_ENERGY/(CONST_me*CONST_c*CONST_c);
        rhs *= ((2.0-s)/(s-1.0))*(pow(Gemax,s-2.0))*(1.0/CONST_me*CONST_c*CONST_c);
        Emin = CONST_me*CONST_c*CONST_c*pow(rhs, 1./(s - 1.0)); /* in cgs units */
    }
    
    pl->nmicro = deltan*(CONST_amu/UNIT_DENSITY);  /* total particle density in code units */
    return Emin/PARTICLES_LP_SPEC_ENERGY;
}

/* ********************************************************************* */
void Particles_LP_UpdateUpstreamSpectra(Particle* pl, double q, double eng_min,
                           double eng_max)
/*!
 * This routine computes updates the particle spectra as it
 * passes through the shock.
 * The energy grid is reset and the distribution becomes a
 * predefined power-law.
 * We initialize \f$ \chi \f$ to be the volume average:
 * \f[
 *     \chi = CE^{-p}\quad\rightarrow\quad
 *     \av{\chi}_i = \frac{C}{\Delta E_i}
 *                   \int_{E_{i-\HALF}}^{E_{i+\HALF}} E^{-p}\, dE
 *                         =
 *     \left\{\begin{array}{ll}
 *        \DS \frac{C}{\Delta E_i}
 *           \Big(E^{1-p}_{i+\HALF} - E^{1-p}_{i-\HALF}\Big)
 *        & \qquad {\rm for} \quad p \ne 1
 *        \\ \noalign{\medskip}
 *        \DS \frac{C}{\Delta E_i}
 *             \log\left(\frac{E_{i+\HALF}}{E_{i-\HALF}}\right)
 *        & \qquad {\rm for} \quad p = 1
 *     \end{array}\right.
 * \f]
 * The constant \f$ C \f$ is chosen so that the total integral is gives
 * the number of microparticles per unit (fluid) density:
 * \f[
 *   \frac{N_{\rm micro}}{\rho} = \int_{E_{\min}}^{E_{\max}} \chi\, dE = \sum_i \Delta E_i\av{\chi}_i
 *     = C (E_{\max}^{1-p} - E_{\min}^{1-p})
 *     \quad\rightarrow\quad
 *     C = \frac{N_{\rm micro}}{\rho}\frac{1}{E_{\max}^{1-p} - E_{\min}^{1-p}}
 * \f]
 *
 * \param [in]  pl       Pointer to the Particle structure.
 * \param [in]  q        Electron spectral momentum index : p^{-q}
 * \param [in]  eng_min  Minimum energy of the updated spectra
 * \param [in]  eng_max  Maximum energy of the updated spectra.
 *********************************************************************** */
{
    int e;
    double lnEmin, lnEmax, dlnE, lnE, N_0;
    double scrh_min, scrh_max;
    double sum = 0.0, alpha1= q-2.0, Cconst;
    double lnEleft, lnEright, lnEmid, lnEnodeleft, lnEnoderight;

    
    if(pl->eng[PARTICLES_LP_NEBINS] < eng_max){

        /* -- Redefine energy grid -- */
        
        lnEmin   = log10(eng_min);
        lnEmax   = log10(eng_max);
        dlnE     = (lnEmax - lnEmin)/((double)PARTICLES_LP_NEBINS);
        scrh_max = pow(eng_max,1.0-alpha1);
        scrh_min = pow(eng_min,1.0-alpha1);
        Cconst   = pl->nmicro/pl->density/(scrh_max - scrh_min);
        
        if (alpha1 == 1.0) {
            printLog ("!!! UpdateUpstreamSpectra(): Ouch.. got to take the log....\n");
            QUIT_PLUTO(1);
        }
        for (e = 0; e <= PARTICLES_LP_NEBINS; e++){
            lnE        = lnEmin + e*dlnE;
            pl->eng[e] = pow(10.0, lnE);
        }
        for (e = 0; e < PARTICLES_LP_NEBINS; e++){  /* Skip last point */
            /* Note: this assumes the power law is defined through
             left energy interface */
            //        N_0        =  (pl->nmicro)*(1.0-alpha1)/(scrh_max - scrh_min);
            //        pl->chi[e] = N_0*pow(pl->eng[e],-alpha1)/pl->density;
            /* -- define chi[i] to be the volume average (in energy) -- */
            
            double eL = pl->eng[e];
            double eR = pl->eng[e+1];
            pl->chi[e] = (pow(eR,-alpha1+1) - pow(eL,-alpha1+1))/(eR - eL);
            pl->chi[e] *= Cconst;
        }
    }

 /* KEEP_OLD : DM: This part is not needed. If the particle has eng > eng_max, no need
 *             to update the energy and chi. Re-copying old to present array is redundant.
 * else{
        for (e = 0; e < PARTICLES_LP_NEBINS; e++){
            pl->eng[e] = pl->eng_old[e];
            pl->chi[e] = pl->chi_old[e];
        }
        pl->eng[PARTICLES_LP_NEBINS] = pl->eng_old[PARTICLES_LP_NEBINS];
    }
*/
    
}
#endif /* PARTICLES_LP_CONV_SPECTRA == YES*/


#endif /* PARTICLES_LP_SPECTRA == YES */
