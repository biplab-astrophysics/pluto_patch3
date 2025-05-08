/* /////////////////////////////////////////////////////////////// */
/*!
\file
\brief Functions to compute the emissivity due to synchrotron 
       and Inverse compton processes from isotropic radiation source
       of Cosmic Microwave Background (CMB) photons for each particle based 
       on its spectral dustribution.

\authors B. Vaidya (bvaidya@unito.it) \n

\date    June 09, 2017
*/
/* ///////////////////////////////////////////////////////////// */
#include "pluto.h"

#if PARTICLES_LP_SPECTRA == YES
void   IC_SingleElectronPower(double, double, double *);
void   IC_ComputeEmissivity_Petruk(Particle *, double, double *);
double Sync_GetKz(double, void *);
void   Sync_GenerateFxAndGx(double, double *, double *);
void   GetCrossProduct(double *, double *, double *);
void   Sync_PolarisationAngle(double *, double *, double *, double *, double *, double *, double *);
int    GetNearestIndex( double, double *, int);
struct Fx_param
{
    double xval;
    double alpha;
};

/* ********************************************************************* */
double Sync_GetKz(double t, void *Fx_p)
/*!
 * This routine computes the value of Modified Bessel Function
 * K_(5/3)(t) using its integral form [Eilek, 1996 Appendix A]. 
 * This required to estimate the synchrotron emissivity of 
 * single electron.
 * 
 * \param [in]   t      Independent variable t
 * \param [in]   Fx_p   Pointer to the structure to modify parameters.  
 * \return  Returns of the value of K_(5/3)(t).
 *  
 *********************************************************************** */
{
  struct Fx_param *Fxp = (struct Fx_param *)Fx_p;
  double alpha = Fxp->alpha;
  double ft;
  double x = Fxp->xval;

  if (alpha < 1.0){ /* For alpha = 2./3. */
    ft = exp(-x*cosh(t))*cosh(alpha*t);
  }else{
    ft = exp(-x*cosh(t))*cosh(alpha*t)/cosh(t);
  }
  return ft;
}

/* ********************************************************************* */
void Sync_GenerateFxAndGx(double x, double *FxIntp, double *GxIntp)
/*!
 * This routine generates the 1D array of F(x) = Int(K(5/3, z)dz)
 * and G(x) = Int(K(2/3,z)dz)
 * on the first call. These functions are required to compute 
 * synchrotron emissivity
 *
 * \param [in]   x         Dimensionless electron energy
 * \param [out]  FxIntp    Interpolated value of F(x)/x
 * \param [out]  GxIntp    Interpolated value of G(x)/x 
 *
 *********************************************************************** */
{
  int i, j, n = 512;
  double IntK5by3, K2by3;
  struct Fx_param Fxp, Gxp;
  
  static double *lnxarr, *Fxarr, *Gxarr;
  double lnxmin = -9.0, lnxmax = 1.5, xn, lnx, scrh;
  double dlnx = (lnxmax - lnxmin)/(n-1), dlnx_1 = 1./dlnx;
  FILE *fp;
	
  if (lnxarr == NULL){
    lnxarr = ARRAY_1D(n, double);
    Fxarr = ARRAY_1D(n, double);
    Gxarr = ARRAY_1D(n, double);
    fp = fopen("fxvals.dat","w");
    for(i=0;i<n;i++){
      lnxarr[i] = lnxmin + i*dlnx;
      scrh = pow(10.0, lnxarr[i]);
      Fxp.xval = scrh;
      Fxp.alpha = 5./3.;   /* The value of index in mod. Bessel function Int(K5/3)*/
      IntK5by3 = GaussQuadrature(Sync_GetKz, &Fxp, 0.0, 32.0, 1600, 5);
      Fxarr[i] = IntK5by3;
      
      Gxp.xval = scrh;
      Gxp.alpha = 2./3.;   /* The value of index in mod. Bessel function K2/3 */
      K2by3 = GaussQuadrature(Sync_GetKz, &Gxp, 0.0, 32.0, 1600, 5);
      Gxarr[i] = K2by3;
      fprintf(fp, "%d \t %12.6e \t %12.6e \t %12.6e\n",i, Fxp.xval, scrh*Fxarr[i], 
	      scrh*Gxarr[i]);
    }
    fclose(fp);
  }
   
  lnx = log10(x);
  
  /* Check for Bounds */
  if (lnx > lnxarr[n-1]){
    *FxIntp = sqrt(CONST_PI/(2.*x))*exp(-x)*(1.0 + 55./(72.*x) - 10151./(10368*x*x));
    *GxIntp = sqrt(CONST_PI/(2.*x))*exp(-x)*(1.0 + 7./(72.*x) - 455./(10368*x*x));
  }else if (lnx < lnxarr[0]){
    double Gam2by3 = 1.354118;
    *FxIntp = Gam2by3*pow(4.0, 1./3.)*pow(x, -2./3.);
    *GxIntp = 0.5*(Gam2by3*pow(4.0, 1./3.)*pow(x, -2./3.));
  }else{
    j  = INT_FLOOR((lnx - lnxmin)*dlnx_1);
    xn = (lnx - lnxarr[j])/dlnx;
    *FxIntp = Fxarr[j] + (Fxarr[j+1] - Fxarr[j])*xn;
    *GxIntp = Gxarr[j] + (Gxarr[j+1] - Gxarr[j])*xn;
  } 
}

/* ********************************************************************* */
void Particles_LP_Sync_Emissivity(Particle *pl,
                                  double freq_GHz, double ThObs,
                                  double *JnuSync, double *StkQ, double *StkU)
/*! 
 * 
 * Routine that computes the total synchrotrn emissivity and polarised
 * Stoke Parameters for a given observed frequency and line of sight angle.
 * The output is obtained in cgs units : ergs/(s*cm^3*Hz*str)
 *
 * \param [in]   pl        Pointer to the Particle Structure.
 * \param [in]   freq_GHz  Observed frequency of synchrotron radiation in GHz.
 * \param [in]   ThObs     Line of Sight Angle subtended from the Z axis in degrees. 
 * \param [out]  JnuSync   Total synchrotron emissivity at the prescribed frequency
 * \param [out]  StkQ      Stoke Q Value from Linear Polarised Synchrotron emission. 
 * \param [out]  StkU      Stoke U Value from Linear Polarised Synchrotron emission. 
 *
 *********************************************************************** */
{
  int e, i;
  double EMids, Jnu = 0.0, Jpol = 0.0, fxbyx, gxbyx, x, Bperp;
  double A_const, B_const, Btot2, cs_polAng, sn_polAng;
  double Dfact = 1.0;
  #if GEOMETRY == CARTESIAN
  double nlos[3] = {sin(CONST_PI*(ThObs/180.)), 0.0,  cos(CONST_PI*(ThObs/180.))};
  #elif GEOMETRY == CYLINDRICAL
  double nlos[3] = {sin(CONST_PI*(ThObs/180.)), cos(CONST_PI*(ThObs/180.)), 0.0};
  #endif
  
  A_const = 1.596331e-10*(freq_GHz/(UNIT_MAGFIELD*PARTICLES_LP_SPEC_ENERGY*PARTICLES_LP_SPEC_ENERGY));
  B_const = 2.344437e-22*UNIT_MAGFIELD;

    
#if PHYSICS == MHD
  double  nonRelSpeed[3] = {0.0, 0.0, 0.0};
  /* Only perpendicular field to LOS is responsible Bperp = |B x nlos| = |B|sin_chi*/
  Sync_PolarisationAngle(pl->mag, nonRelSpeed, nlos, &Dfact, &cs_polAng,
                         &sn_polAng, &Bperp);

/* -- No emission when B is aligned with line of sight -- */

  if (Bperp <= 0.0){
    *JnuSync = 0.0; 
    *StkQ    = 0.0;
    *StkU    = 0.0;
    return;
  }

  A_const *= 1.0/Bperp;
  B_const *= Bperp;
   
 #elif PHYSICS == RMHD
/* We use without loss of generality LOS along Z axis. ONLY CARTESIAN */
/* Relativistic corrections are applied to transform to local emission frame (Del Zanna 2006)*/
  Sync_PolarisationAngle(pl->mag, pl->speed, nlos, &Dfact, &cs_polAng, &sn_polAng, &Bperp);

  if (Bperp <= 0.0){
    *JnuSync = 0.0; 
    *StkQ    = 0.0;
    *StkU    = 0.0;
    return;
  }
  //Bperp = sqrt(Btot2)*sin_chi;
        
  A_const *= 1./(Dfact*Bperp); /* nu = D*nu' */
  B_const *= Bperp*Dfact*Dfact; /* jnu = D^2*jnu'*/
#endif
      
/* The Mid-point bins are repeated here !! Improve*/
  for (e=0; e < PARTICLES_LP_NEBINS; e++){
    EMids = 0.5*(pl->eng[e]+pl->eng[e+1]);
    x = A_const/(EMids*EMids);
    if (x != x){
      print("WARNING! : NaN in normalized spectral energy\n");
      print("Particle : [%d, %d], Spectral Info : %le %le \n",
             pl->id, e, EMids, Bperp);
      QUIT_PLUTO(1);
    }else{
      Sync_GenerateFxAndGx(x, &fxbyx, &gxbyx);	  
      Jnu  += x*fxbyx*pl->chi[e]*(pl->eng[e+1] - pl->eng[e]);
      Jpol += x*gxbyx*pl->chi[e]*(pl->eng[e+1] - pl->eng[e]);
    }  
  }
   
  *JnuSync = B_const*Jnu*pl->density*(UNIT_DENSITY/CONST_mp); 
  *StkQ = B_const*Jpol*(2.0*cs_polAng*cs_polAng - 1.)*pl->density*(UNIT_DENSITY/CONST_mp);
  *StkU = B_const*Jpol*(2.0*cs_polAng*sn_polAng)*pl->density*(UNIT_DENSITY/CONST_mp);

}

/* ********************************************************************* */
void Sync_PolarisationAngle(double *B, double *V, double *nlos, double *Dfact, 
			                double *csPolAng, double *snPolAng, double *Bperp)
/*!
 * Compute angle of polarisation required to compute Stoke Parameters from
 * the total emissivity.
 * Appropriate Relativistic corrections are incoprated following the work by 
 * Lyutikov (2203) & Del Zanna (2006)
 *
 * \param [in]   B          Magnetic field vector interpolated on a macro-particles
 * \param [in]   V          Three Velocity vector interpolated on a macro-particles
 * \param [in]   nlos       Line of sight vector. 
 * \param [out]  Dfact      Doppler Factor.
 * \param [out]  csPolAng   Cosine of the Polarisation Angle to compute Stoke Parameters
 * \param [out]  snPolAng   Sine of the Polarisation Angle to compute Stoke Parameters
 * \param [out]  snChi      Sine of Angle between the B field and line of sight vector 
 *                          in jet frame.
 *
 *********************************************************************** */
{
  int dir;
  double Vtot2, Vdotn, LGam, Bdotn, BdotV, ndotqP, qPMag2, csBmag;
  double qPVec[3], ncrqP[3], scrh1[3], scrh2[3], scrh3[3], eField[3], nPrime[3];
  //double Bobs[3];
  double magB2, magB, scrh_Bperp;
  double l[3] = {0.0,1.0, 0.0}, ncrl[3], unitB[3];
  
  Vtot2 = DOT_PRODUCT(V, V);
  Vdotn = DOT_PRODUCT(V, nlos);
  Bdotn = DOT_PRODUCT(B, nlos);
  BdotV = DOT_PRODUCT(B, V);
  magB2  = DOT_PRODUCT(B, B);

  if (magB2 <= 0.0) { /* Return with 0 values for no field */
      *Bperp = 0.0; 
      *csPolAng = 0.0;
      *snPolAng = 0.0;
      return;      
      }

  LGam = 1./sqrt(1. - Vtot2);
  *Dfact = 1./(LGam*(1.0 - Vdotn));

  for(dir=0;dir<3;dir++){
    scrh1[dir] = B[dir];
    scrh2[dir] = V[dir]*Bdotn - B[dir]*(Vdotn);
    scrh3[dir] = V[dir]*(LGam/(LGam + 1))*BdotV;
    qPVec[dir] = scrh1[dir] + scrh2[dir] - scrh3[dir];
  }

  GetCrossProduct(nlos, qPVec, ncrqP);
  qPMag2 = DOT_PRODUCT(qPVec, qPVec);
  ndotqP = DOT_PRODUCT(nlos, qPVec);

  for(dir=0;dir<3;dir++){
    eField[dir] = ncrqP[dir]/sqrt(qPMag2 - ndotqP*ndotqP);
  //  Bobs[dir] = (1./sqrt(1.0 - BdotV*BdotV))*(B[dir] - (LGam/(LGam + 1))*BdotV*V[dir]);
  }

  GetCrossProduct(nlos, l, ncrl);
 
  *csPolAng = DOT_PRODUCT(eField, ncrl);
  *snPolAng = DOT_PRODUCT(eField, l);

  for(dir=0;dir<3;dir++){
    scrh1[dir] = (*Dfact)*nlos[dir];
    scrh2[dir] = (*Dfact)*LGam*V[dir]*((LGam/(1.0 + LGam))*Vdotn - 1.0);
    nPrime[dir] = scrh1[dir] + scrh2[dir];
  }
 
  #if PHYSICS == MHD
    magB = sqrt(magB2);
    for(dir = 0; dir < 3; dir++) unitB[dir] = B[dir]/magB;
    csBmag = DOT_PRODUCT(unitB, nPrime);
    if (csBmag*csBmag >= 1.0 || csBmag != csBmag) *Bperp = 0; else
    *Bperp = magB*sqrt(1.0 - csBmag*csBmag);

  #elif PHYSICS == RMHD 
    scrh_Bperp = magB2 - (*Dfact)*(*Dfact)*Bdotn*Bdotn + 2.0*LGam*(*Dfact)*(Bdotn)*(BdotV);
    if (scrh_Bperp <= 0.0) scrh_Bperp = 0.0;
    else scrh_Bperp = sqrt(scrh_Bperp)/LGam;
    *Bperp = scrh_Bperp;

  #else
    print("! Wrong PHYSICS. \n");
    QUIT_PLUTO(1):
  #endif

}

/* ********************************************************************* */
void GetCrossProduct(double *a, double *b, double *acrb)
/*!
 *
 * Function to compute the cross product of two vectors a and b.
 *
 * \param [in]  a      Input Vector a
 * \param [in]  b      Input Vector a
 * \param [out] acrb   Output Vector that has the cross product a x b
 *
 *********************************************************************** */
{
  
  acrb[IDIR] = a[JDIR]*b[KDIR] - a[KDIR]*b[JDIR];
  acrb[JDIR] = a[KDIR]*b[IDIR] - a[IDIR]*b[KDIR];
  acrb[KDIR] = a[IDIR]*b[JDIR] - a[JDIR]*b[IDIR];
 
}

/* ********************************************************************* */
int GetNearestIndex(double value, double *x, int len )
/*!
 *
 * Computes the index of the nearest neighbour in a 1D array.
 *  
 * \param [in] value   The input value whose nearest index is sought.
 * \param [in] x       1D Array of from which the index is to be 
 *                    obtained. 
 * \param [in] len     Length of the Input array.
 * \returns An integer which is the index of the Nearest point.
 *
 *********************************************************************** */
{
  double dist;
  int idx;
  int i;
  
  idx = -1;
  dist = 1.0e40;
  for ( i = 0; i < len; i++ ) {
    double newDist = value - x[i];
    if ( newDist > 0 && newDist < dist ) {
      dist = newDist;
      idx = i;
    }
  }

  return idx;
}

/* ********************************************************************* */
void IC_SingleElectronPower(double SpecE, double freq_GHz, double *PowSE)
/*!
 *
 * Estimates the power emitted by single electron at the Observed 
 * Frequency (user-defined) as it interacts with Isotropic radiation 
 * field of CMB photons. This assumes that the flow is non-relativistic.
 * Typically used to estimate IC Power from Supernovae.
 * Approximations in the Thompson's limit used here are adopted from 
 * Petruk, A & A, Vol. 499, 2009 [Eqs. 14 and 33]
 *
 * \param [in]  SpecE     Electron energy in cgs units.
 * \param [in]  freq_GHz  Observed frequency of synchrotron radiation in GHz.
 * \param [out] PowSE     Power radiatied due to Single Electron (Nonrelativistic
 *                       Fliud)
 *
 *********************************************************************** */
{
  double kTcmb, mc2, hbar, hbar3, e_cgs, e2, e4, LorG, E_emit, Gam, Emax;
  double const1, const2, x, eta0, etac, FuncI = 0.0;
  //double scrh;
  mc2 = CONST_me*CONST_c*CONST_c;
  kTcmb = CONST_kB*2.728;
  e_cgs = 4.806529695e-10;
  e2 = e_cgs*e_cgs;
  e4 = e2*e2;
  hbar = CONST_h/(2.0*CONST_PI);
  hbar3 = hbar*hbar*hbar;
  LorG = SpecE/mc2;
  const1 = 2.0*e4*kTcmb;
  const2 = CONST_PI*hbar3*CONST_c*CONST_c*LorG*LorG;
  E_emit = CONST_h*freq_GHz*1.0e9;  

  Gam = 4.0*kTcmb*LorG/mc2;
  Emax = Gam*LorG*mc2/(1.0 + Gam);
  if (E_emit < Emax){
    etac = kTcmb*E_emit/(mc2*mc2);
    eta0 = E_emit*E_emit/(4.0*LorG*mc2*(SpecE - E_emit));
    x = eta0/etac;
    if (x < 0.0){ 
      printf("! IC_SingleElectronPower : Negative x \n");
      QUIT_PLUTO(1);
    }
    /* For Thompson's cross-section (Eq. 14) */
    FuncI = ((CONST_PI*CONST_PI)/6.)*etac;
    *PowSE = (const1/const2)*FuncI; /* in (ergs/s)/erg */
  }else{
    *PowSE = 0.0;
  }

}

/* ********************************************************************* */
void IC_ComputeEmissivity_Petruk(Particle *pl, double freq_GHz, double *JnuIC)
/*!
 *
 * Estimates the power per volume per energy emitted by an ensemble of electron N(E) 
 * with Isotropic radiation field of CMB photons. This assumes that the 
 * flow is non-relativistic and can be typically
 * used to estimate IC Power from Supernovae.
 *
 * Multiplication with a factor of h/(4*pi) estimates emissivity JnuIC in units 
 * of ergs/s.Hz.cm^3.str for the MHD module. 
 * 
 * \param [in]   pl        Pointer to the Particle Structure.
 * \param [in]   freq_GHz  Observed frequency of InverseCompton radiation in GHz.
 * \param [out]  JnuIC     Total InverseCompton emissivity at the 
 *                         prescribed frequency
 *
 *********************************************************************** */
{
  int e;
  double Emids, specE, deltaE;
  double Jnu = 0.0, PowSE;

  /* The Mid-point bins are repeated here !! Improve */
  for (e=0; e < PARTICLES_LP_NEBINS; e++){
    Emids = 0.5*(pl->eng[e+1] + pl->eng[e]);
		
    deltaE = (pl->eng[e+1] - pl->eng[e])*(PARTICLES_LP_SPEC_ENERGY/(CONST_me*CONST_c*CONST_c));
		/* This is dgamma (no units)*/
    
		specE = Emids*PARTICLES_LP_SPEC_ENERGY /* This energy in ergs */;
    
		IC_SingleElectronPower(specE, freq_GHz, &PowSE); /*Single electron power : PowSE is obtained in units of (ergs/s)/erg */
    
		Jnu += pl->chi[e]*PowSE*deltaE*pl->density*(UNIT_DENSITY/CONST_mp);	/* in units of (ergs/s cm^3)/(erg)*/
  }
	*JnuIC = Jnu*(CONST_h/(4.0*CONST_PI)); /* in units of ergs/(s.Hz.cm^3.str) */
}

/* ********************************************************************* */
void Particles_LP_IC_Emissivity(Particle *pl, double freq_GHz, double ThObs, 
				double *JnuIC)
/*!
 * Estimates the power emitted by an ensemble of electron N(E)
 * with Isotropic radiation field of CMB photons.
 * For non-relativistic flow approximations in the Thompson's limit are taken from 
 * Petruk et. al. 2009, typically used for Supernovae.
 * For the relativistic flow approximations in the Thompson's limit used here are 
 * adopted from Dermer et. al. 1995.
 * The relativistic implementation therefore account
 * of beaming of incident CMB photon and also related relativistic effects.
 * The output --> Total InverseCompton emissivity at the prescribed frequency
 * is obtained in units of ergs/(s*cm^3*str)
 *
 * \param [in]   pl        Pointer to the Particle Structure.
 * \param [in]   freq_GHz  Observed frequency of InverseCompton radiation in GHz.
 * \param [in]   ThObs     Line of Sight Angle subtended from the Z axis in degrees. 
 * \param [out]  JnuIC     Total InverseCompton emissivity at the 
 *                         prescribed frequency
 *
 *********************************************************************** */
{
#if PHYSICS == MHD
  double JnuICMHD;
  IC_ComputeEmissivity_Petruk(pl, freq_GHz, &JnuICMHD);
  *JnuIC = JnuICMHD;
#endif

#if PHYSICS == RMHD
  int e,ineed;
  double SpecMids[PARTICLES_LP_NEBINS];
  double Tcmb = 2.728, beta,Dfact, ph_nuInc, Vdotn, Vtot2 ;
  double eps_cmb_rest, eps_cmb_emit, A_const, Eemit, eps_rat;  
  double nlos[3] = {sin(CONST_PI*(ThObs/180.)), 0.0,  cos(CONST_PI*(ThObs/180.))};
  
  Vdotn = DOT_PRODUCT(pl->speed, nlos);
  Vtot2 = DOT_PRODUCT(pl->speed, pl->speed);
  beta = sqrt(Vtot2);
  Dfact = 1./(pl->lorG*(1.0-Vdotn));
  ph_nuInc = freq_GHz*1.0e9/Dfact;
  eps_cmb_emit = CONST_h*ph_nuInc/(CONST_me*CONST_c*CONST_c);
  eps_cmb_rest = CONST_kB*Tcmb/(CONST_me*CONST_c*CONST_c);
  eps_rat = eps_cmb_emit/eps_cmb_rest;
  A_const = CONST_sigmaT*CONST_sigma*pow(Tcmb,4.0)/(2.0*CONST_PI*eps_cmb_rest);
  A_const *= sqrt(eps_rat*Dfact*(1 + Vdotn/beta)/(1.0 + beta));
  
  Eemit = CONST_me*CONST_c*CONST_c*sqrt(eps_cmb_emit*(1.0 + beta)/(Dfact*(1.0 + Vdotn/beta)*eps_cmb_rest));
  if (Eemit != Eemit){
    print("!IC_ComputeEmissivity : NAN Encoutered in Eemit\n");
    print("Vdotn : %12.5e, Beta : %12.5e, Doppler Factor : %12.5e\n",Vdotn, beta, Dfact);
    QUIT_PLUTO(1);
  }

  Eemit /= CONST_me*CONST_c*CONST_c; /* This is Gamma_Emit */
	
	for(e=0;e<PARTICLES_LP_NEBINS;e++){
		SpecMids[e] = 0.5*(pl->eng[e+1] + pl->eng[e])*(PARTICLES_LP_SPEC_ENERGY/CONST_me*CONST_c*CONST_c); /* This is gamma array from spectrum. */
	}
  
  ineed = GetNearestIndex(Eemit, SpecMids, PARTICLES_LP_NEBINS);

  if (ineed < 0){
    print("!WARNING - IC_ComputeEmissivity : Needed energy for IC emission is out of bounds\n");
    print("Particle : [%d], E_emit : %12.5e, Spectra_Min : %12.5e, Spectra_Max : %12.5e\n",
          pl->id, Eemit, pl->eng[0], pl->eng[PARTICLES_LP_NEBINS]);
    *JnuIC = 0.0;
  }else{
    *JnuIC = Dfact*Dfact*A_const*pl->chi[ineed]*pl->density*(UNIT_DENSITY/CONST_mp);
		/* This is in units of ergs/(s*cm^3*str) so essentially its nu*Jnu */
  }

#endif
}
#endif
