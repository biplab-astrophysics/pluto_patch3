#include "pluto.h"

#ifndef UNIT_PRS
  #define UNIT_PRS ((UNIT_DENSITY)*POW2(UNIT_VELOCITY))
#endif

#ifndef UNIT_ENR
  #define UNIT_ENR  (UNIT_PRS)
#endif

void InitializePolytropicCoeff()
{
  int i;
  for (i=1; i<g_npolytrope; i++){
    g_polytropeCoeff[i] = g_polytropeCoeff[i-1]*
                          pow(g_maxPolytropeDensity[i-1], 
                              g_polytropeGamma[i-1]-g_polytropeGamma[i]);
  }
}

/* ********************************************************************* */
double Gamma(double rho)
/*!
 * Calculate the polytropic index gamma for a given density.
 * 
 * \param [in]  rho   density of the cell
 *
 * \return  This function return the the polytropic index.
 *********************************************************************** */
{ 
  int n;
  double gamma;
  
  if (rho*UNIT_DENSITY <= g_maxPolytropeDensity[0]){
    return g_polytropeGamma[0];
  }else if (rho*UNIT_DENSITY > g_maxPolytropeDensity[g_npolytrope-1]){
    return g_polytropeGamma[g_npolytrope-1];
  }else{
    for (n=1; n<g_npolytrope; n++){
      if ((rho*UNIT_DENSITY > g_maxPolytropeDensity[n-1]) && 
        (rho*UNIT_DENSITY <= g_maxPolytropeDensity[n])){
        return g_polytropeGamma[n];
      }
    }
  }
}

/* ********************************************************************* */
double Pressure(double rho)
/*!
 * Define the pressure for a given density.
 * 
 * \param [in]  rho   density of the cell
 *
 * \return  This function return the pressure of the cell.
 *********************************************************************** */
{
  int n;
  double K, gamma;
  
  if (rho*UNIT_DENSITY <= g_maxPolytropeDensity[0]){
    K = g_polytropeCoeff[0];
    gamma = g_polytropeGamma[0];
  }else if (rho*UNIT_DENSITY > g_maxPolytropeDensity[g_npolytrope-1]){
    K = g_polytropeCoeff[g_npolytrope-1];
    gamma = g_polytropeGamma[g_npolytrope-1];
  }else{
    for (n=1; n<g_npolytrope; n++){
      if ((rho*UNIT_DENSITY > g_maxPolytropeDensity[n-1]) && 
        (rho*UNIT_DENSITY <= g_maxPolytropeDensity[n])){
        K = g_polytropeCoeff[n];
        gamma = g_polytropeGamma[n];
        break;
      }
    }
  }
  return K*pow(rho*UNIT_DENSITY,gamma)/UNIT_PRS;
}

/* ********************************************************************* */
double GetSoundSpeed(double rho)
/*!
 * Define the sound speed for a given density.
 * 
 * \param [in]  rho   density of the cell
 *
 * \return  This function return the pressure of the cell.
 *********************************************************************** */
{
  int n;
  double K, gamma, prs;
  
  if (rho*UNIT_DENSITY <= g_maxPolytropeDensity[0]){
    K = g_polytropeCoeff[0];
    gamma = g_polytropeGamma[0];
  }else if (rho*UNIT_DENSITY > g_maxPolytropeDensity[g_npolytrope-1]){
    K = g_polytropeCoeff[g_npolytrope-1];
    gamma = g_polytropeGamma[g_npolytrope-1];
  }else{
    for (n=1; n<g_npolytrope; n++){
      if ((rho*UNIT_DENSITY > g_maxPolytropeDensity[n-1]) && 
        (rho*UNIT_DENSITY <= g_maxPolytropeDensity[n])){
        K = g_polytropeCoeff[n];
        gamma = g_polytropeGamma[n];
        break;
      }
    }
  }
  
  /* sound speed cs = sqrt(gamma*prs/rho) = gamma*K*rho**(gamma-1) */
  return sqrt(K*pow(rho*UNIT_DENSITY,gamma-1.))/UNIT_VELOCITY;
}
 
 
/* ********************************************************************* */
double InternalEnergy(double rho)
/*!
 * Define the internal energy (rhoe).
 * 
 * \param [in]  rho   density of the cell
 *
 * \return  This function return the internal energy of the cell.
 *********************************************************************** */
{
  int n;
  double K, gamma;
  
  if (rho*UNIT_DENSITY <= g_maxPolytropeDensity[0]){
    K = g_polytropeCoeff[0];
    gamma = g_polytropeGamma[0];
  }else if (rho*UNIT_DENSITY > g_maxPolytropeDensity[g_npolytrope-1]){
    K = g_polytropeCoeff[g_npolytrope-1];
    gamma = g_polytropeGamma[g_npolytrope-1];
  }else{
    for (n=1; n<g_npolytrope; n++){
      if ((rho*UNIT_DENSITY > g_maxPolytropeDensity[n-1]) && 
        (rho*UNIT_DENSITY <= g_maxPolytropeDensity[n])){
        K = g_polytropeCoeff[n];
        gamma = g_polytropeGamma[n];
        break;
      }
    }
  }
  return (K*pow(rho*UNIT_DENSITY,gamma)/(gamma-1.))/UNIT_ENR;
}

/* ********************************************************************* */
void SoundSpeed2 (const State *p, int beg, int end, int pos, Grid *grid)
/*!
 * Define the square of the sound speed.
 * 
 * \param [in]   p    pointer to a state structure
 * \param [in]  beg   initial index of computation 
 * \param [in]  end   final   index of computation
 * \param [in]  pos   an integer specifying the spatial position 
 *                    inside the cell (only for spatially-dependent EOS)
 * \param [in]  grid  pointer to an array of Grid structures
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int  i;
  double gamma;

  #if (PHYSICS == HD) || (PHYSICS == MHD)
  for (i = beg; i <= end; i++){
    gamma = Gamma(p->v[i][RHO]);
    p->a2[i] = gamma*p->v[i][PRS]/p->v[i][RHO];
  }
  #elif (PHYSICS == RHD) || (PHYSICS == RMHD) || (PHYSICS == ResRMHD)
    #error POLYTROPIC EOS is not compatible with the physics module
  #endif
}

/* ********************************************************************* */
void Enthalpy (double **v, double *h, int beg, int end)
/*!
 * Compute the enthalpy.
 *
 * \param [in]    v   1D array of primitive quantities
 * \param [in]    h   1D array of enthalpy values
 * \param [in]  beg   initial index of computation 
 * \param [in]  end   final   index of computation
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  int i;
  double gmmr, theta, gamma;


/* ---------------------------------------------------------------
              Classical equations of state
   --------------------------------------------------------------- */

  #if (PHYSICS == HD) || (PHYSICS == MHD)
   for (i = beg; i <= end; i++){
     gamma = Gamma(v[i][RHO]);
     gmmr = gamma/(gamma-1.);   
     h[i] = gmmr*v[i][PRS]/v[i][RHO];
   }
  #elif (PHYSICS == RHD) || (PHYSICS == RMHD) || (PHYSICS == ResRMHD)
   #error POLYTROPIC EOS is not compatible for this physics module.
  #endif
}
