/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Isothermal collapse problem.

  Collapse of an isothermal uniform non-rotating gas sphere 
  under self-gravity as described in section 4.4.1 of
  Mandal et al., 2023, ApJS, 268, 40.

  \author A. Mandal  (amandal@aip.de)
  \date   April 25, 2024
  
  \b References:
     - "A Self-gravity module for the PLUTO code"
        Mandal A., Mukherjee D., Mignone A., 2023, ApJS, 268, 40
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

int first_call = 1;
#define UNIT_PRESSURE  ((UNIT_DENSITY)*POW2(UNIT_VELOCITY))

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*! 
 * The Init() function can be used to assign initial conditions as
 * as a function of spatial position.
 *
 * \param [out] v   a pointer to a vector of primitive variables
 * \param [in] x1   coordinate point in the 1st dimension
 * \param [in] x2   coordinate point in the 2nd dimension
 * \param [in] x3   coordinate point in the 3rdt dimension
 *
 * The meaning of x1, x2 and x3 depends on the geometry:
 * \f[ \begin{array}{cccl}
 *    x_1  & x_2    & x_3  & \mathrm{Geometry}    \\ \noalign{\medskip}
 *     \hline
 *    x    &   y    &  z   & \mathrm{Cartesian}   \\ \noalign{\medskip}
 *    R    &   z    &  -   & \mathrm{cylindrical} \\ \noalign{\medskip}
 *    R    & \phi   &  z   & \mathrm{polar}       \\ \noalign{\medskip}
 *    r    & \theta & \phi & \mathrm{spherical} 
 *    \end{array}
 *  \f]
 *
 * Variable names are accessed by means of an index v[nv], where
 * nv = RHO is density, nv = PRS is pressure, nv = (VX1, VX2, VX3) are
 * the three components of velocity, and so forth.
 *
 *********************************************************************** */
{
  double r;
  double rho_cl = 1.0;
  double T = 1000.;
  double rho_c, P_c;
  int n;
  double gamma, K, cs, alpha, r0, xhi;
  
  n = 1;
  
  cs = sqrt(CONST_kB*T/(2.31*CONST_amu));
  gamma = 1. + (1./(double)n);
  K = POW2(cs);
  
  rho_c = 1.e-8/UNIT_DENSITY;
  P_c = K*pow(rho_c*UNIT_DENSITY, gamma)/UNIT_PRESSURE;
  
  alpha = sqrt(K*((double) n + 1.)*pow(rho_c*UNIT_DENSITY, (1.-(double)n)/(double)n)/(4.*CONST_PI*CONST_G))/UNIT_LENGTH;
  

  r0 = CONST_PI*alpha;

  if (first_call){
    g_npolytrope = 1;
    g_polytropeCoeff[0] = K;
    g_maxPolytropeDensity[0] = 1e30;
    //g_maxPolytropeDensity[1] = 5.0*1e-15;
    //g_maxPolytropeDensity[2] = 1.e30;
    g_polytropeGamma[0] = gamma;
    //g_polytropeGamma[1] = 5./3.;
    //g_polytropeGamma[2] = 5./3.;
  
    InitializePolytropicCoeff();
  
    first_call = 0;
  }
  
  
  //g_gamma = 5./3.;
  r = sqrt(x1*x1 + x2*x2 + x3*x3);
  
  xhi = r/alpha;
  double xhi_0 = 3.140714;
  
  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[VX3] = 0.0;
  if (xhi<= xhi_0){
    v[RHO] = rho_c*sin(xhi)/xhi;
    v[PRS] = P_c*POW2(sin(xhi)/xhi);
  }else{
    v[RHO] = rho_c*sin(xhi_0)/xhi_0;
    v[PRS] = P_c*POW2(sin(xhi_0)/xhi_0);
  }
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*! 
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/*! 
 *  Perform runtime data analysis.
 *
 * \param [in] d the PLUTO Data structure
 * \param [in] grid   pointer to array of Grid structures  
 *
 *********************************************************************** */
{
  /*
  int i, j, k;
  
  double max_prs, max_dens;
  
  max_prs = -1e99;
  max_dens = -1e99;
  DOM_LOOP(k,j,i){
    max_prs = MAX(max_prs,d->Vc[PRS][k][j][i]);
    max_dens = MAX(max_dens, d->Vc[RHO][k][j][i]);
  }
  MPI_Allreduce(MPI_IN_PLACE, &max_prs, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &max_dens, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  
  if (prank==0){
    double p = Pressure(max_dens);
    double gamma = 1. + (1./5.);
    double p1 = 7.198678e+08*pow(max_dens*UNIT_DENSITY,gamma)/UNIT_PRESSURE;
    printf("%.3e %.3e %.3e %.3e\n", max_prs, max_dens,p,p1);
    
  }
  */
}
#if PHYSICS == MHD
/* ********************************************************************* */
void BackgroundField (double x1, double x2, double x3, double *B0)
/*!
 * Define the component of a static, curl-free background 
 * magnetic field.
 *
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 * \param [out] B0 array containing the vector componens of the background
 *                 magnetic field
 *********************************************************************** */
{
   B0[0] = 0.0;
   B0[1] = 0.0;
   B0[2] = 0.0;
}
#endif

/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid) 
/*! 
 *  Assign user-defined boundary conditions.
 *
 * \param [in,out] d  pointer to the PLUTO data structure containing
 *                    cell-centered primitive quantities (d->Vc) and 
 *                    staggered magnetic fields (d->Vs, when used) to 
 *                    be filled.
 * \param [in] box    pointer to a RBox structure containing the lower
 *                    and upper indices of the ghost zone-centers/nodes
 *                    or edges at which data values should be assigned.
 * \param [in] side   specifies the boundary side where ghost zones need
 *                    to be filled. It can assume the following 
 *                    pre-definite values: X1_BEG, X1_END,
 *                                         X2_BEG, X2_END, 
 *                                         X3_BEG, X3_END.
 *                    The special value side == 0 is used to control
 *                    a region inside the computational domain.
 * \param [in] grid  pointer to an array of Grid structures.
 *
 *********************************************************************** */
{
  int   i, j, k, nv;
  double  *x1, *x2, *x3;

  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];

  if (side == 0) {    /* -- check solution inside domain -- */
    DOM_LOOP(k,j,i){}
  }

  if (side == X1_BEG){  /* -- X1_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X1_END){  /* -- X1_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X2_BEG){  /* -- X2_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X2_END){  /* -- X2_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X3_BEG){  /* -- X3_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X3_END){  /* -- X3_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }
}

#if BODY_FORCE != NO
/* ********************************************************************* */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*!
 * Prescribe the acceleration vector as a function of the coordinates
 * and the vector of primitive variables *v.
 *
 * \param [in] v  pointer to a cell-centered vector of primitive 
 *                variables
 * \param [out] g acceleration vector
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 *
 *********************************************************************** */
{
  g[IDIR] = 0.0;
  g[JDIR] = 0.0;
  g[KDIR] = 0.0;
}
/* ********************************************************************* */
double BodyForcePotential(double x1, double x2, double x3)
/*!
 * Return the gravitational potential as function of the coordinates.
 *
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 * 
 * \return The body force potential \f$ \Phi(x_1,x_2,x_3) \f$.
 *
 *********************************************************************** */
{
  return 0.0;
}
#endif
