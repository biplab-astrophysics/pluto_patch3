/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief   Boundary update functions for the Multigrid solver.

  \authors A. Mandal (amandal@aip.de)
  \date    December, 2022
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void DefineBoundary(double ***rho, MGGrid *grid, BoundaryStruct boundary)
/*! 
 * Calculate the boundary values at the cell interfaces along the physical
 * boundaries using multipole expansion of the density field. This function
 * only used for the isolated boundary conditionsthe gravitational potential.
 *
 * The gravitation potental at a distace r is calculated as
 * \f[
 *    \Phi = -G\sum_{l=0}^{l_max} \frac{Q_{l0,C} (r)}{r^{l+1}} P_{l0}(cos\theta)
 *           -2G\sum_{l=1}^{lmax} \sum_{m=1}^{l} [Q_{lm,C} cos(m\phi) + Q_{lm,S} sin(m\phi)]*
 *           \frac{P_{lm}(cos\theta)}{r^{r+1}}
 *           
 *    \qquad {\rm where} \qquad
 *    Q_{lm,C} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') cos(m\phi'), \\
 *    Q_{lm,S} = frac{(l-m)!}{(l+m)!} \int d^3\vec{x}' \rho(\vec{x}') \times
 *                                r'^{l} P_{lm}(cos\theta') sin(m\phi').
 * \f]
 * where P_{lm}(cos\theta) are the associated Legendre Polynomials.
 *
 * \param [in]      rho      pointer to the density array.
 * \param [in]      grid     poniter to the MGGrid structure.
 * \param [in, out] boundary boundary structure containing the potential values
 *                           at the cell interfaces of the physical boundary.  
 *
 * \return  This function has no return value.
 *
 *\b Reference
 *   - Mandal et al., 2021, MNRAS, 508, 4 (Eq. C5, Appendix C).
 *********************************************************************** */
{
  int    i, j, k;
  double *x, *y, *z, *xl, *yl, *zl, *xr, *yr, *zr;
  double xcm, ycm, zcm;
  
  
  x = grid->x[IDIR];
  y = grid->x[JDIR];
  z = grid->x[KDIR];
  
  xl = grid->xl[IDIR];
  yl = grid->xl[JDIR];
  zl = grid->xl[KDIR];
  
  xr = grid->xr[IDIR];
  yr = grid->xr[JDIR];
  zr = grid->xr[KDIR];
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  /* calculate the centre of mass of the density distribution */
  CalculateCOM(rho, grid, &xcm, &ycm, &zcm);

  int l, m, lmax;

  #ifdef MP_LMAX
    lmax = MP_LMAX;
  #else
    lmax = 4;
  #endif

  int lm_size = (lmax+1)*(lmax+2)/2;
  
  /* ------------------------------------------------------------------------
     Arrays to store the moments. The arrays store the values of moments 
     in the ascending order of (l,m) pair, i.e, the array elements corrospond
     to the moments for (0,0), (1,0), (1,1), (2,0), (2,1), (2,2) .... 
     ------------------------------------------------------------------------ */
     
  double *Qlm_C = ARRAY_1D(lm_size, double); /* Containing cos terms */
  double *Qlm_S = ARRAY_1D(lm_size, double); /* Containing sin terms */
  
  /* Caclucate the moments */
  CalculateMoments(rho, grid, lmax, xcm, ycm, zcm, Qlm_C, Qlm_S);
  
  int    idx, idx1, idx2;
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  double r, costh, phi;
  double assLegPoly1, assLegPoly2;

  double *assLegPoly = NULL;
  double pot;

  /* x1-beg boundary */
  if (lbound[IDIR] != 0){
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;

    /* ---------------------------------------------------------------------------
       Define a array to store the values of P_{lm}(cos\theta) for each (l,m) pair
       at each cell at the boundary. In this way, the previously calculated values
       for lower (l,m) can be used in the reccursion relation to calculate P_{lm}
       for higher values of (l,m). This saves computational time. 
       --------------------------------------------------------------------------- */
        
    assLegPoly = ARRAY_1D(lm_size, double);

    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){

        r     = sqrt(POW2(z[k]-zcm) + POW2(y[j]-ycm) + POW2(xl[ibeg]-xcm));
        costh = (z[k]-zcm)/r;

        phi   = atan2(y[j]-ycm, xl[ibeg]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;
        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){

            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            /* values for (l-1,m) and (l-2,m) are only needed for recursion relation
               is l-m >= 2. Otherwise, the polynomials have compact analytical form */
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.xbound[0][k][j] = pot;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }
  
  /* x1-end boundary */
  if (rbound[IDIR] != 0){

    assLegPoly1 = 0.0; assLegPoly2 = 0.0;
    
    assLegPoly = ARRAY_1D(lm_size, double);

    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){

        r     = sqrt(POW2(z[k]-zcm) + POW2(y[j]-ycm) + POW2(xr[iend]-xcm));
        costh = (z[k]-zcm)/r;

        phi   = atan2(y[j]-ycm, xr[iend]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;
        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){

            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.xbound[1][k][j] = pot;;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }
  
  /* x2-beg boundary */
  if (lbound[JDIR] !=0 ){
  
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;
    
    assLegPoly = ARRAY_1D(lm_size, double);

    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
      
        r      = sqrt(POW2(z[k]-zcm) + POW2(yl[jbeg]-ycm) + POW2(x[i]-xcm));
        costh  = (z[k]-zcm)/r;

        phi   = atan2(yl[jbeg]-ycm, x[i]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){

            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.ybound[0][k][i] = pot;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }
  
  /* x2-end boundary */
  if (rbound[JDIR] !=0 ){
  
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;
    
    assLegPoly = ARRAY_1D(lm_size, double);

    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){

        r      = sqrt(POW2(z[k]-zcm) + POW2(yr[jend]-ycm) + POW2(x[i]-xcm));
        costh  = (z[k]-zcm)/r;

        phi   = atan2(yr[jend]-ycm, x[i]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
          
            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.ybound[1][k][i] = pot;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }  
  
  /* x3-beg boundary */
  if (lbound[KDIR] !=0){
  
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;
    
    assLegPoly = ARRAY_1D(lm_size, double);

    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
      
        r     = sqrt(POW2(zl[kbeg]-zcm) + POW2(y[j]-ycm) + POW2(x[i]-xcm));
        costh = (zl[kbeg]-zcm)/r;

        phi   = atan2(y[j]-ycm, x[i]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){

            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.zbound[0][j][i] = pot;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }
  
  /* x3-end boundary */
  if (rbound[KDIR] !=0 ){
  
    assLegPoly1 = 0.0; assLegPoly2 = 0.0;
    
    assLegPoly = ARRAY_1D(lm_size, double);

    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){

        r     = sqrt(POW2(zr[kend]-zcm) + POW2(y[j]-ycm) + POW2(x[i]-xcm));
        costh = (zr[kend]-zcm)/r;

        phi   = atan2(y[j]-ycm, x[i]-xcm);
        phi   = phi<0.0 ? phi + 2.*CONST_PI : phi;

        pot = 0.0;

        for (l=0; l<=lmax; l++){
          for (m=0; m<=l; m++){
          
            idx = (l*(l+1)/2) + m;
            idx1 = (l*(l-1)/2) + m;
            idx2 = ((l-1)*(l-2)/2) + m;
            
            if (l-m >= 2){
              assLegPoly1 = assLegPoly[idx1];
              assLegPoly2 = assLegPoly[idx2];
            }
            
            assLegPoly[idx] = calassocLegPolyLM(l, m, assLegPoly1, assLegPoly2, costh);
            
            pot += -( Qlm_C[idx]*cos(m*phi) + 
                      Qlm_S[idx]*sin(m*phi) )*assLegPoly[idx]/pow(r,l+1);
          }
        }
        boundary.zbound[1][j][i] = pot;
      }
    }
    FreeArray1D((void *) assLegPoly);
  }

  FreeArray1D((void *) Qlm_C);
  FreeArray1D((void *) Qlm_S);

  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif    
}


/* ********************************************************************* */
void BoundaryReconstruct(double ***u, BoundaryStruct boundary, MGGrid *grid)
/*! 
 * Fill the cell centered values at the ghost cell from the values at the 
 * cell edges (as computed from the multipole expansion) by linear extrapolation 
 * method. For example, for the two boundaries at the start and end points of x1
 * axis,
 * \f[
 *    \Phi_{0,j,k}   = 2\Phi_{1/2,j,k} - \Phi_{1,j,k}, \\
 *    \Phi_{N+1,j,k} = 2\Phi_{N+1/2,j,k} - \Phi{N,j,k}.
 * \f]
 * where \Phi_{1/2,j,k} and \Phi_{N+1/2,j,k} are the potential values at the
 * edges of the first and last active cell in the global domain. Similar 
 * procedure is also applied for x2 and x3 dimension. This is only required 
 * for an isolated BC. For periodic BC, the ghost cell values are filled 
 * obeying periodicity.
 *
 * \param [in, out]  u         pointer to the solution array.
 * \param [in]       boundary  boundary structure containing the boundary values
 *                             of gravitational potential at the cell edges along
 *                             the physical boundary.
 * \param [in]       grid      pointer to MGGrid structure.
 *
 * \return  This fuction has no return value.
 
 *\b Reference
     - Mandal et al., 2023, ApJS, 268, 40 (Eq. 18, 19).
 *********************************************************************** */
{
  int i, j, k, m;
  int nx, ny, nz;
  
  nx = grid->np_int[IDIR];
  ny = grid->np_int[JDIR];
  nz = grid->np_int[KDIR];
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  /* For isolated boundary conditions on the gravitational potential */
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    /* x1-beg boundary */
    if (lbound[IDIR] !=0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = 2.*boundary.xbound[0][k][j] - u[k][j][ibeg];
          
          for (m=2; m<=gp; m++){
            u[k][j][ibeg-m] = 2.*boundary.xbound[0][k][j] - u[k][j][ibeg+(m-1)];
          }
        }
      }
    }
    
    /* x1-end boundary */
    if (rbound[IDIR] !=0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][iend+1] = 2.*boundary.xbound[1][k][j] - u[k][j][iend];
          
          for (m=2; m<=gp; m++){
            u[k][j][iend+m] = 2.*boundary.xbound[1][k][j] - u[k][j][iend-(m-1)];
          }
        }
      }
    }
  
    /* x2-beg boundary */
    if (lbound[JDIR] !=0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = 2.*boundary.ybound[0][k][i] - u[k][jbeg][i];
          
          for (m=2; m<=gp; m++){
            u[k][jbeg-m][i] = 2.*boundary.ybound[0][k][i] - u[k][jbeg+(m-1)][i];
          }
        }
      }
    }
    
    /* x2-end boundary */
    if (rbound[JDIR] !=0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jend+1][i] = 2.*boundary.ybound[1][k][i] - u[k][jend][i];
          
          for (m=2; m<=gp; m++){
            u[k][jend+m][i] = 2.*boundary.ybound[1][k][i] - u[k][jend-(m-1)][i];
          }
        }
      }
    }
    
    /* x3-beg boundary */
    if (lbound[KDIR] !=0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = 2.*boundary.zbound[0][j][i] - u[kbeg][j][i];
          
          for (m=2; m <= gp; m++){
            u[kbeg-m][j][i] = 2.*boundary.zbound[0][j][i] - u[kbeg+(m-1)][j][i];
          }
        }
      }
    }
    
    /* x3-end boundary */
    if (rbound[KDIR] !=0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kend+1][j][i] = 2.*boundary.zbound[1][j][i] - u[kend][j][i];
          
          for (m=2; m<=gp; m++){
            u[kend+m][j][i] = 2.*boundary.zbound[1][j][i] - u[kend-(m-1)][j][i];
          }
        }
      }
    }
  #endif
  
  /* For periodic BC */
  #if GRAV_BOUNDARY == GRAV_PERIODIC
  /* ----------------------------------------------------------------- 
     populate the ghost cells if the boundary is periodic
     but dimension is not parally decompsed (i,e nproc[dim] == 1).
     If nproc[dim] > 1, the ghost cell values will be automatically
     updated during the boundary exchange
    ------------------------------------------------------------------ */
    int  par_dim[3] = {0, 0, 0};
    
    DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
               par_dim[1] = grid->nproc[JDIR] > 1;  ,
               par_dim[2] = grid->nproc[KDIR] > 1;)
    
    /* x1-direction */           
    if (par_dim[IDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){

          for (i=0; i<gp; i++)             u[k][j][i] = u[k][j][i+nx];
          for (i=iend+1; i<=iend+gp; i++)  u[k][j][i] = u[k][j][i-nx];
        }
      }
    }
    
    /* x2-direction */
    if (par_dim[JDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){

          for (j=0; j<gp; j++)             u[k][j][i] = u[k][j+ny][i];
          for (j=jend+1; j<=jend+gp; j++)  u[k][j][i] = u[k][j-ny][i];
        }
      }
    }
    
    /* x3-direction */
    if (par_dim[KDIR] == 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){

          for (k=0; k<gp; k++)             u[k][j][i] = u[k+nz][j][i];
          for (k=kend+1; k<=kend+gp; k++)  u[k][j][i] = u[k-nz][j][i];
        }
      }
    }
  #endif
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif  
}
