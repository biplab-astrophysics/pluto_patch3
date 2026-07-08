/* ////////////////////////////////////////////// */
/*!
  \brief Functions to correct for Periodic BC for sink particles
         using the EwaldCorrection
  
  \author A. Mandal
  \date   July 25, 2023
  
  */
/* ///////////////////////////////////////////// */

#include "pluto.h"

#if SINK_BOUNDARY == PERIODIC

#ifndef sinkEwaldN
  #define  sinkEwaldN  64
#endif

#ifndef sinkEwaldSeriesN
  #define  sinkEwaldSeriesN  5
#endif

/* ********************************************************************* */
void CalculateEwaldField()
/*!
 * Precompute the Ewald correction field for periodic gravitational
 * interactions in a triply-periodic domain.
 *
 * This routine evaluates the long-range contribution of the periodic
 * Green’s function for Newtonian gravity using a standard Ewald
 * decomposition into real-space and Fourier-space sums.
 *
 * The total correction field is defined as:
 *
 * \f[
 *   \mathbf{F}(\mathbf{r}) =
 *   \mathbf{F}_{\mathrm{real}}(\mathbf{r})
 * + \mathbf{F}_{\mathrm{fourier}}(\mathbf{r})
 * - \frac{\mathbf{r}}{r^3}
 * \f]
 *
 * where:
 *  - the real-space contribution sums over periodic images in physical space,
 *  - the Fourier-space contribution sums over reciprocal lattice vectors,
 *  - the last term subtracts the singular self-contribution.
 *
 * The real-space part is computed as:
 *
 * \f[
 *   \mathbf{F}_{\mathrm{real}} =
 *   \sum_{\mathbf{n}}
 *   \left[
 *   \mathrm{erfc}(\alpha r_{\mathbf{n}})
 *   + \frac{2 \alpha r_{\mathbf{n}}}{\sqrt{\pi}}
 *     e^{-\alpha^2 r_{\mathbf{n}}^2}
 *   \right]
 *   \frac{\mathbf{r}_{\mathbf{n}}}{r_{\mathbf{n}}^3}
 * \f]
 *
 * where \f$\mathbf{r}_{\mathbf{n}} = \mathbf{r} + \mathbf{n}L\f$
 * and the sum runs over periodic image vectors within a truncated radius.
 *
 * The Fourier-space contribution is given by:
 *
 * \f[
 *   \mathbf{F}_{\mathrm{fourier}} =
 *   \sum_{\mathbf{h}\neq 0}
 *   \frac{2 \pi}{V}
 *   \frac{e^{-k^2/(4\alpha^2)}}{k^2}
 *   \sin(\mathbf{k}\cdot\mathbf{r}) \, \mathbf{h}
 * \f]
 *
 * where \f$\mathbf{h}\f$ are integer wavevectors and anisotropic box
 * scaling is applied for non-cubic domains.
 *
 * The parameter \f$\alpha\f$ controls the real/fourier splitting scale,
 * and the summations are truncated using spherical cutoffs in both
 * real and Fourier spaces for efficiency.
 *
 * The computed field is stored on a 3D grid:
 *
 * \f[
 *   \mathbf{EwaldField}(i,j,k)
 * \f]
 *
 * and distributed across MPI ranks using a domain decomposition,
 * followed by a global reduction.
 *
 * \note The implementation assumes a rectangular periodic box and
 *       applies anisotropic rescaling in the Fourier summation for
 *       non-unity aspect ratios.
 *
 * \note The self-interaction term is explicitly subtracted to avoid
 *       divergence at \f$r = 0\f$.
 *
 * \attention This routine is computationally expensive and typically
 *            executed only once during initialization.
 *
 * \param [out] EwaldField  precomputed Ewald correction force field
 *
 *********************************************************************** */
{
  int    i, j, k, nx, ny, nz, idim;
  int    es_nx, es_ny, es_nz, es_nrx, es_nry, es_nrz;
  int    es_nfx, es_nfy, es_nfz, ni, nj, nk, hi, hj, hk;
  int    index, chunk;
  double Lx, Ly, Lz, es_rad2;
  double ewald_xmax, ewald_ymax, ewald_zmax, Linv, Linv2, alpha, ewc;
  double ratio_p1, ratio_p2, ratio_pinv1, ratio_pinv2;
  double cr1, cr2, cr3, cf1, cf2, cf3, ewald_term;
  double x, y, z, xni, yni, zni, rni, alpharni, hsq, kx, r;

  double ****locEwaldF;

  nx = sinkEwaldN;
  ny = sinkEwaldN;
  nz = sinkEwaldN;

  Lx = g_domLength[IDIR];
  Ly = g_domLength[JDIR];
  Lz = g_domLength[KDIR];

  es_nx = sinkEwaldSeriesN;
  es_ny = sinkEwaldSeriesN;
  es_nz = sinkEwaldSeriesN;

  es_rad2 = (double)sinkEwaldSeriesN*sinkEwaldSeriesN;

  ewald_xmax = 0.5*Lx;
  ewald_ymax = 0.5*Ly;
  ewald_zmax = 0.5*Lz;

  dx_ewald = (double)(nx-1)/ewald_xmax;
  dy_ewald = (double)(ny-1)/ewald_ymax;
  dz_ewald = (double)(nz-1)/ewald_zmax;
  

  Linv = 1./Lx;

  ratio_p1 = Ly/Lx;
  ratio_p2 = Lz/Lx;

  ratio_pinv1 = 1./ratio_p1;
  ratio_pinv2 = 1./ratio_p2;

  es_nrx = es_nfx = sinkEwaldSeriesN;
  es_nry = es_nfy = ceil(sinkEwaldSeriesN/ratio_p1);
  es_nrz = es_nfz = ceil(sinkEwaldSeriesN/ratio_p2);

  cr1 = 1.0;
  cr2 = ratio_p1*ratio_p1;
  cr3 = ratio_p2*ratio_p2;

  cf1 = 1.0;
  cf2 = 1.0/cr2;
  cf3 = 1.0/cr3;

  Linv2 = Linv/(CONST_PI*ratio_p1*ratio_p2);
  alpha = 2.0*Linv;
  ewc = pow(CONST_PI*Linv/alpha,2.);

  EwaldField = ARRAY_4D(3,nz,ny,nx,double);
  locEwaldF  = ARRAY_4D(3,nz,ny,nx,double);

  for (k=0; k<nz; k++){
    for (j=0; j<ny; j++){
      for (i=0; i<nx; i++){

        for (idim=0; idim<DIMENSIONS; idim++){
          EwaldField[idim][k][j][i] = 0.;
          locEwaldF[idim][k][j][i] = 0.;
        }
      }
    }
  }
  for (k=0; k<nz; k++){
    for (j=0; j<ny; j++){
      for (i=0; i<nx; i++){

        for (idim=0; idim<DIMENSIONS; idim++){
          EwaldField[idim][k][j][i] = 0.;
          locEwaldF[idim][k][j][i] = 0.;
        }

        index = k*ny*nx + j*nx + i;
        chunk = nx*ny*nz/g_nprocs + 1;

        if ((index >= prank*chunk) && (index < (prank+1)*chunk)){
          x = i*ewald_xmax/(double)(nx-1);
          y = j*ewald_ymax/(double)(ny-1);
          z = k*ewald_zmax/(double)(nz-1);

          for (nk = -es_nrz; nk<=es_nrz; nk++){
            for (nj = -es_nry; nj<=es_nry; nj++){
              for (ni = -es_nrx; ni<=es_nrx; ni++){
                if ((cr1*ni*ni + cr2*nj*nj + cr3*nk*nk)<= es_rad2){

                  xni = x + ni*Lx;
                  yni = y + nj*Ly;
                  zni = z + nk*Lz;
                  rni = sqrt(xni*xni + yni*yni + zni*zni);

                  alpharni = alpha*rni;
                  ewald_term = (erfc(alpharni) + (2.0*alpharni/sqrt(CONST_PI))*exp(-alpharni*alpharni))/pow(rni + 1e-99,3.);

                  locEwaldF[IDIR][k][j][i] += ewald_term*xni;
                  locEwaldF[JDIR][k][j][i] += ewald_term*yni;
                  locEwaldF[KDIR][k][j][i] += ewald_term*xni;
                  
                }
              }
            }
          }
          
          for (hk = -es_nfz; hk<=es_nfz; hk++){
            for (hj = -es_nfy; hj<=es_nfy; hj++){
              for (hi = -es_nfx; hi<=es_nfx; hi++){
                if ((hi*hi + hj*hj + hk*hk)>0 && ((cf1*hi*hi + cf2*hj*hj + cf3*hk*hk)<= es_rad2)){

                  hsq = hi*hi + pow(hj*ratio_pinv1,2.) + pow(hk*ratio_pinv2, 2.);
                  kx = 2.*CONST_PI*Linv*(hi*x + hj*y*ratio_pinv1 + hk*z*ratio_pinv2);

                  ewald_term = (2.*Linv2*Linv2/hsq)*exp(-ewc*hsq)*sin(kx);

                  locEwaldF[IDIR][k][j][i] += ewald_term*hi;
                  locEwaldF[JDIR][k][j][i] += ewald_term*hj;
                  locEwaldF[KDIR][k][j][i] += ewald_term*hk;
                }
              }
            }
          }

          r = sqrt(x*x + y*y + z*z);
          locEwaldF[IDIR][k][j][i] = -locEwaldF[IDIR][k][j][i] 
                                     + x/pow(r+1.e-99,3.);
          locEwaldF[JDIR][k][j][i] = -locEwaldF[JDIR][k][j][i] 
                                     + y/pow(r+1.e-99,3.);
          locEwaldF[KDIR][k][j][i] = -locEwaldF[KDIR][k][j][i] 
                                     + z/pow(r+1.e-99,3.);
        }
      }
    }
  }
  #ifdef PARALLEL
    MPI_Allreduce((char *)locEwaldF[0][0][0], 
                  (char *) EwaldField[0][0][0], 
                  3*nx*ny*nz, MPI_DOUBLE, 
                  MPI_SUM, MPI_COMM_WORLD);
  #endif

  FreeArray4D((void *) locEwaldF);
}

/* ********************************************************************* */
void EwaldCorrection(double x, double y, double z, 
                     double *xc, double *yc, double *zc)
/*!
 * Interpolate the precomputed Ewald correction field at an arbitrary
 * spatial location using trilinear interpolation.
 *
 * This routine evaluates the periodic gravitational correction force
 * by sampling the discrete Ewald field \f$\mathbf{F}_{\mathrm{Ewald}}\f$
 * defined on a uniform auxiliary grid and interpolating it to the
 * requested position \f$(x,y,z)\f$.
 *
 * The continuous coordinates are mapped to normalized Ewald-grid indices:
 *
 * \f[
 *   i = x \, \Delta x_{\mathrm{Ewald}}, \quad
 *   j = y \, \Delta y_{\mathrm{Ewald}}, \quad
 *   k = z \, \Delta z_{\mathrm{Ewald}}
 * \f]
 *
 * and the fractional distances within the cell are used to construct
 * trilinear weights:
 *
 * \f[
 *   w_{000} = (1-p)(1-q)(1-r), \quad
 *   w_{001} = (1-p)(1-q)r, \quad \ldots \quad
 *   w_{111} = pqr
 * \f]
 *
 * where \f$p, q, r \in [0,1]\f$ denote the local fractional coordinates
 * inside the Ewald grid cell.
 *
 * The interpolated correction is then obtained as:
 *
 * \f[
 *   \mathbf{F}(x,y,z) =
 *   \sum_{a,b,c \in \{0,1\}}
 *   w_{abc} \, \mathbf{F}_{\mathrm{Ewald}}(i+a, j+b, k+c)
 * \f]
 *
 * separately for each Cartesian component.
 *
 * Boundary checks ensure that the interpolation indices remain inside
 * the valid Ewald grid domain. Out-of-bounds access results in a fatal
 * error, as the Ewald field is only defined on a finite precomputed
 * support.
 *
 * \note This routine assumes a uniform Ewald grid constructed during
 *       initialization by CalculateEwaldField().
 *
 * \note Trilinear interpolation is used for efficiency; higher-order
 *       interpolation is not required due to the smoothness of the
 *       Ewald correction field.
 *
 * \param [in]  x,y,z   physical coordinates where the correction is evaluated
 * \param [out] xc      x-component of Ewald correction force
 * \param [out] yc      y-component of Ewald correction force
 * \param [out] zc      z-component of Ewald correction force
 *
 *********************************************************************** */
{
  int    i, j, k, ip1, jp1, kp1;
  double idouble, jdouble, kdouble, p, q, r, omp, omq, omr;
  double c1, c2, c3, c4, c5, c6, c7, c8;

  idouble = x*dx_ewald;
  jdouble = y*dy_ewald;
  kdouble = z*dz_ewald;

  i = floor(idouble);
  j = floor(jdouble);
  k = floor(kdouble);

  if (i<0 || i>= sinkEwaldN){
    printf("%d, %d, %.5lf %.5lf %.5lf %d %d\n",g_stepNumber,g_intStage,x,dx_ewald,idouble,i,sinkEwaldN);
    printf("EwaldCorrection error(): Ewald field i (= %d ) out of limits\n",i);
    QUIT_PLUTO(1);
  }
  if (j<0 || j>= sinkEwaldN){
    printf("EwaldCorrection error(): Ewald field j (= %d ) out of limits\n",j);
    QUIT_PLUTO(1);
  }
  if (k<0 || k>= sinkEwaldN){
    printf("EwaldCorrection error(): Ewald field k (= %d ) out of limits\n",k);
    QUIT_PLUTO(1);
  }

  p = idouble - (double)i;
  q = jdouble - (double)j;
  r = kdouble - (double)k;

  omp = 1.0 - p;
  omq = 1.0 - q;
  omr = 1.0 - r;

  ip1 = MIN(i+1, sinkEwaldN-1);
  jp1 = MIN(j+1, sinkEwaldN-1);
  kp1 = MIN(k+1, sinkEwaldN-1); 

  c1 = omp * omq * omr;
  c2 = omp * omq * r;
  c3 = omp * q   * omr;
  c4 = omp * q   * r;
  c5 =  p  * omq * omr;
  c6 =  p  * omq * r;
  c7 =  p  *  q  * omr;
  c8 =  p  *  q  * r;

  *xc =   c1*EwaldField[IDIR][k][j][i]     + c2*EwaldField[IDIR][kp1][j][i]
        + c3*EwaldField[IDIR][k][jp1][i]   + c4*EwaldField[IDIR][kp1][jp1][i]
        + c5*EwaldField[IDIR][k][j][ip1]   + c6*EwaldField[IDIR][kp1][j][ip1]
        + c7*EwaldField[IDIR][k][jp1][ip1] + c8*EwaldField[IDIR][kp1][jp1][ip1];

  *yc =   c1*EwaldField[JDIR][k][j][i]     + c2*EwaldField[JDIR][kp1][j][i]
        + c3*EwaldField[JDIR][k][jp1][i]   + c4*EwaldField[JDIR][kp1][jp1][i]
        + c5*EwaldField[JDIR][k][j][ip1]   + c6*EwaldField[JDIR][kp1][j][ip1]
        + c7*EwaldField[JDIR][k][jp1][ip1] + c8*EwaldField[JDIR][kp1][jp1][ip1];

  *zc =   c1*EwaldField[KDIR][k][j][i]     + c2*EwaldField[KDIR][kp1][j][i]
        + c3*EwaldField[KDIR][k][jp1][i]   + c4*EwaldField[KDIR][kp1][jp1][i]
        + c5*EwaldField[KDIR][k][j][ip1]   + c6*EwaldField[KDIR][kp1][j][ip1]
        + c7*EwaldField[KDIR][k][jp1][ip1] + c8*EwaldField[KDIR][kp1][jp1][ip1];

}

/* ********************************************************************* */
void CorrectForPeriodicBC(double *x, double *y, double *z)
/*!
 * Apply periodic boundary conditions using the minimum-image convention
 * for Cartesian coordinates.
 *
 * This routine shifts a displacement vector \f$(x,y,z)\f$ into the
 * primary simulation domain by enforcing periodicity along each axis.
 * The correction ensures that separations between two points are always
 * computed using the shortest periodic distance.
 *
 * For each coordinate component, the following mapping is applied:
 *
 * \f[
 *   x \leftarrow x \pm L_x \quad \text{if} \quad |x| > L_x/2
 * \f]
 *
 * and similarly for \f$y\f$ and \f$z\f$, where \f$L_x, L_y, L_z\f$
 * are the domain lengths in each direction.
 *
 * This implements the minimum-image convention commonly used in
 * particle–particle and particle–mesh gravitational calculations to
 * avoid discontinuities at periodic boundaries.
 *
 * \note This routine assumes that the input is a displacement vector,
 *       not an absolute coordinate.
 *
 * \note Only a single wrap is applied; it assumes that the domain
 *       length is large enough that no coordinate exceeds one box
 *       length in magnitude.
 *
 * \param [in,out] x   x-component of displacement vector
 * \param [in,out] y   y-component of displacement vector
 * \param [in,out] z   z-component of displacement vector
 *
 *********************************************************************** */
{
  if (*x <  -0.5*g_domLength[IDIR])  *x = *x + g_domLength[IDIR];
  if (*x > +0.5*g_domLength[IDIR])  *x = *x - g_domLength[IDIR];
  if (*y <  -0.5*g_domLength[JDIR])  *y = *y + g_domLength[JDIR];
  if (*y > +0.5*g_domLength[JDIR])  *y = *y - g_domLength[JDIR];
  if (*z <  -0.5*g_domLength[KDIR])  *z = *z + g_domLength[KDIR];
  if (*z > +0.5*g_domLength[KDIR])  *z = *z - g_domLength[KDIR];
  
}

#endif

