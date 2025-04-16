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

void CalculateEwaldField()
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
          locEwaldF[IDIR][k][j][i] = -locEwaldF[IDIR][k][j][i] + x/pow(r+1.e-99,3.);
          locEwaldF[JDIR][k][j][i] = -locEwaldF[JDIR][k][j][i] + y/pow(r+1.e-99,3.);
          locEwaldF[KDIR][k][j][i] = -locEwaldF[KDIR][k][j][i] + z/pow(r+1.e-99,3.);
        }
      }
    }
  }
  #ifdef PARALLEL
    MPI_Allreduce((char *)locEwaldF[0][0][0], (char *) EwaldField[0][0][0], 3*nx*ny*nz, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif

  FreeArray4D((void *) locEwaldF);
}


void EwaldCorrection(double x, double y, double z, double *xc, double *yc, double *zc)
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

void CorrectForPeriodicBC(double *x, double *y, double *z)
{
  if (*x <  -0.5*g_domLength[IDIR])  *x = *x + g_domLength[IDIR];
  if (*x > +0.5*g_domLength[IDIR])  *x = *x - g_domLength[IDIR];
  if (*y <  -0.5*g_domLength[JDIR])  *y = *y + g_domLength[JDIR];
  if (*y > +0.5*g_domLength[JDIR])  *y = *y - g_domLength[JDIR];
  if (*z <  -0.5*g_domLength[KDIR])  *z = *z + g_domLength[KDIR];
  if (*z > +0.5*g_domLength[KDIR])  *z = *z - g_domLength[KDIR];
  
}

#endif

