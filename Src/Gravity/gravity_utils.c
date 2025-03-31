/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Single grid solver for gravity.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "pluto.h"

void ResetArray(void* arr, int n, size_t dsize)
{
  memset(arr, '\0', n*dsize);
}

void CalculateGravAcceleration(Data *d, Grid *grd)
{
  int i, j, k, dir;
  double ***pot = d->Gpot;
  int par_dim[3];
  int uniform = 1;

  for (dir=0; dir<3; dir++){
    if (grd->uniform[dir] == 1){ 
      uniform *= 1;
    }else{
      uniform *= 0;
    }
  }

  if (uniform){
    double **dx = grd->dx;

    if (grd->nghost[IDIR]>=3){ /* higher order derivative if enough ghost points are there */
      for (k=KBEG-1; k<=KEND+1; k++){
        for (j=JBEG-1; j<=JEND+1; j++){
          for (i=IBEG-1; i<=IEND+1; i++){
            d->acc_g[IDIR][k][j][i] = -((2./3.)*(pot[k][j][i+1] - pot[k][j][i-1]) - (1./12.)*(pot[k][j][i+2] - pot[k][j][i-2]))/dx[IDIR][i];
            d->acc_g[JDIR][k][j][i] = -((2./3.)*(pot[k][j+1][i] - pot[k][j-1][i]) - (1./12.)*(pot[k][j+2][i] - pot[k][j-2][i]))/dx[JDIR][j];
            d->acc_g[KDIR][k][j][i] = -((2./3.)*(pot[k+1][j][i] - pot[k-1][j][i]) - (1./12.)*(pot[k+2][j][i] - pot[k-2][j][i]))/dx[KDIR][k];
          }
        }
      }
    }else{
      for (k=KBEG-1; k<=KEND+1; k++){ /*first order derivative */
        for (j=JBEG-1; j<=JEND+1; j++){
          for (i=IBEG-1; i<=IEND+1; i++){
            d->acc_g[IDIR][k][j][i] = -0.5*(pot[k][j][i+1] - pot[k][j][i-1])/dx[IDIR][i];
            d->acc_g[JDIR][k][j][i] = -0.5*(pot[k][j+1][i] - pot[k][j-1][i])/dx[JDIR][j];
            d->acc_g[KDIR][k][j][i] = -0.5*(pot[k+1][j][i] - pot[k-1][j][i])/dx[KDIR][k];
          }
        }
      }  
    }
  }else{
    double dxp, dyp, dzp, dxm, dym, dzm;
    double *x, *y, *z;
    for (k=KBEG-1; k<= KEND+1; k++){
      for (j=JBEG-1; j<= JEND+1; j++){
        for (i=IBEG-1; i<= IEND+1; i++){
          /*
          dxp = grid->x[IDIR][i+1] - grid->x[IDIR][i];
          dxm = grid->x[IDIR][i] - grid->x[IDIR][i-1];
          dyp = grid->x[JDIR][j+1] - grid->x[JDIR][j];
          dym = grid->x[JDIR][j] - grid->x[JDIR][j-1];
          dzm = grid->x[KDIR][k+1] - grid->x[KDIR][k];
          dzm = grid->x[KDIR][k] - grid->x[KDIR][k-1];
          */
          x = grd->x[IDIR];
          y = grd->x[JDIR];
          z = grd->x[KDIR];

          d->acc_g[IDIR][k][j][i] = -(pot[k][j][i+1] - pot[k][j][i-1])/(x[i+1] - x[i-1]);
          d->acc_g[JDIR][k][j][i] = -(pot[k][j+1][i] - pot[k][j-1][i])/(y[j+1] - y[j-1]);
          d->acc_g[KDIR][k][j][i] = -(pot[k+1][j][i] - pot[k-1][j][i])/(z[k+1] - z[k-1]);
        } 
     } 
   }
  
  }

  DIM_EXPAND(par_dim[0] = grd->nproc[IDIR] > 1;  ,
             par_dim[1] = grd->nproc[JDIR] > 1;  ,
             par_dim[2] = grd->nproc[KDIR] > 1;)
  #ifdef PARALLEL
    DIM_LOOP(dir) AL_Exchange_dim ((char *)d->acc_g[dir][0][0], par_dim, SZ);
  #endif
}

double CalculateMeanSource(double ***S, MGGrid *grid)
{
  int    i,j,k;
  double dx, dy, dz;
  double s, vol;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  double ***dvol = grid->dV;
  s = 0.;
  vol = 0.;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        s += S[k][j][i]*dvol[k][j][i];
        vol += dvol[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vol,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  #endif
  
  return s/vol;
}

void UpdateBoundary(double ***u, double ***Y, MGGrid *grd)
{
  int i, j, k;

  int gp = grd->gp; 
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];

  for (j=jbeg; j<=jend; j++){
    for (i=ibeg; i<=iend; i++){
      for (k=0; k<gp; k++){
        Y[k][j][i] = u[k][j][i];
      }
      for (k=kend+1; k<=kend+gp; k++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=0; i<gp; i++){
        Y[k][j][i] = u[k][j][i];
      }
      for (i=iend+1; i<=iend+gp; i++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }
  
  for (k=kbeg; k<=kend; k++){
    for (i=ibeg; i<=iend; i++){
      for (j=0; j<gp; j++){
        Y[k][j][i] = u[k][j][i];
      }
      for (j=jend+1; j<=jend+gp; j++){
        Y[k][j][i] = u[k][j][i];
      }
    }
  }  
}

void FillGhostSingleGrid(double ***u, MGGrid *grd)
{
  int i,j,k,m;
  int gp = grd->gp; 
  
  int ibeg = grd->lbeg[IDIR], iend = grd->lend[IDIR];
  int jbeg = grd->lbeg[JDIR], jend = grd->lend[JDIR];
  int kbeg = grd->lbeg[KDIR], kend = grd->lend[KDIR];
  
  int *lbound = grd->lbound;
  int *rbound = grd->rbound;
  
  /* x1-beg boundary */
  if (lbound[IDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (m=2; m<=gp; m++){
          u[k][j][ibeg-m] = 2.*u[k][j][ibeg-(m-1)] - u[k][j][ibeg-(m-2)];
        }
      }
    }
  }
  
  /* x1-end boundary */
  if (rbound[IDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (j=jbeg; j<=jend; j++){
        for (m=2; m<=gp; m++){
          u[k][j][iend+m] = 2.*u[k][j][iend+(m-1)] - u[k][j][iend +(m-2)];
        }
      }
    }
  }
  
  /* x2-beg boundary */
  if (lbound[JDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[k][jbeg-m][i] = 2.*u[k][jbeg-(m-1)][i] - u[k][jbeg-(m-2)][i];
        }
      }
    }
  }
  
  /* x2-end boundary */
  if (rbound[JDIR] !=0){
    for (k=kbeg; k<=kend; k++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[k][jend+m][i] = 2.*u[k][jend+(m-1)][i] - u[k][jend+(m-2)][i];
        }
      }
    }
  }
  
  /* x3-beg boundary */  
  if (lbound[KDIR] !=0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[kbeg-m][j][i] = 2.*u[kbeg-(m-1)][j][i] - u[kbeg-(m-2)][j][i];
        }
      }
    }
  }
  
  /* x3-end boundary. */
  if (rbound[KDIR] !=0){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        for (m=2; m<=gp; m++){
          u[kend+m][j][i] = 2.*u[kend+(m-1)][j][i] - u[kend+(m-2)][j][i];
        }
      }
    }
  }
}

MGGrid *MakeSingleGrid(Grid *grd)
{
  int i, j, k, idim;
  int rank;
  int gp = MAX(MAX(grd->nghost[0], grd->nghost[1]),grd->nghost[2]);
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  
  MGGrid *grid = malloc(sizeof(MGGrid));

  int Nx_glob = grd->np_int_glob[IDIR];
  int Ny_glob = grd->np_int_glob[JDIR];
  int Nz_glob = grd->np_int_glob[KDIR];
  
  grid->gp = gp;
  
  dlmin_loc = 1e99;
  int uniform = 1;
  
  for (idim=0; idim<3; idim++){
    if (grd->uniform[idim] == 1){
      uniform *= 1;
    }else{
      uniform *= 0;
    }  
  }
  grid->uniform = uniform;
  
  for (idim=0; idim<3; idim++){

    grid->lbound[idim] = grd->lbound[idim];
    grid->rbound[idim] = grd->rbound[idim];
    grid->nproc[idim]  = grd->nproc[idim];
    grid->coord[idim]  = grd->rank_coord[idim];

    grid->np_int_glob[idim] = grd->np_int_glob[idim];
    grid->np_tot_glob[idim] = grid->np_int_glob[idim] + 2*gp;
    grid->np_int[idim]    = grd->np_int[idim];
    grid->np_tot[idim]    = grid->np_int[idim] + 2*gp;
    
    grid->lbeg[idim]    = gp;
    grid->lend[idim]    = gp + grid->np_int[idim] - 1;
    
    grid->x[idim]      = ARRAY_1D(grid->np_tot[idim], double);
    grid->xl[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->xr[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->dx[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    
    for (i=grd->lbeg[idim]-gp; i<=grd->lend[idim]+gp; i++){
      grid->x[idim][i-grd->lbeg[idim]+gp]  = grd->x[idim][i];
      grid->xl[idim][i-grd->lbeg[idim]+gp] = grd->xl[idim][i];
      grid->xr[idim][i-grd->lbeg[idim]+gp] = grd->xr[idim][i];
      grid->dx[idim][i-grd->lbeg[idim]+gp] = grd->dx[idim][i];
    }
    
    dxmin_loc = 1e99;
    /* if not uniform then calculate the forward and backward difference */
    if (!grid->uniform){
      grid->dxp[idim] = ARRAY_1D(grid->np_tot[idim], double);
      grid->dxm[idim] = ARRAY_1D(grid->np_tot[idim], double);
      
      for (i=grid->lbeg[idim]; i<= grid->lend[idim]; i++){
        grid->dxp[idim][i] = grid->x[idim][i+1] - grid->x[idim][i];
        grid->dxm[idim][i] = grid->x[idim][i] - grid->x[idim][i-1];
        dxmin_loc = MIN(dxmin_loc,MIN(grid->dxp[idim][i],grid->dxm[idim][i]));
      }
      
      dxmin_glob = dxmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grid->dxmin[idim] = dxmin_glob;
      dlmin_loc = MIN(dlmin_loc, dxmin_glob);
    }
    dlmin_glob = dlmin_loc;
    #ifdef PARALLEL
    MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    #endif
    grid->dlmin = dlmin_glob;
  }
  
  grid->dV = ARRAY_3D(grid->np_tot[KDIR],
                      grid->np_tot[JDIR],
                      grid->np_tot[IDIR], double);
  for (k=grid->lbeg[KDIR]; k<=grid->lend[KDIR]; k++){
    for (j=grid->lbeg[JDIR]; j<=grid->lend[JDIR]; j++){
      for (i=grid->lbeg[IDIR]; i<=grid->lend[IDIR]; i++){
        grid->dV[k][j][i] = grid->dx[0][i]*grid->dx[1][j]*grid->dx[2][k];
      }
    }
  }
  #ifdef PARALLEL
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
     
    grid->rank = rank;
            
    MPI_Comm comm;
    AL_Get_comm(SZ, &comm);
    grid->comm = comm;
      
    MPI_Comm cartcomm;
    AL_Get_cart_comm(SZ, &cartcomm);
    grid->cartcomm = cartcomm;
      
    grid->l_nbr = ARRAY_1D(3, int);
    grid->r_nbr = ARRAY_1D(3, int);
      
    AL_Get_nleft(SZ, grid->l_nbr);
    AL_Get_nright(SZ, grid->r_nbr);
      
    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
      int left_rank, right_rank;
      int left_coord[3], right_coord[3];

      for (idim=0; idim<3; idim++){
        if (grid->lbound[idim] != 0){
          for (j=0; j<3; j++){
            left_coord[j] = grid->coord[j];
          }
          left_coord[idim] = grid->nproc[idim]-1;
        
          MPI_Cart_rank(cartcomm,left_coord,&left_rank);
          grid->l_nbr[idim] = left_rank;
        }
          
        if (grid->rbound[idim] != 0){
          for (j=0; j<3; j++){
            right_coord[j] = grid->coord[j];
          }
          right_coord[idim] = 0;
        
          MPI_Cart_rank(cartcomm,right_coord,&right_rank);
          grid->r_nbr[idim] = right_rank;
        }
      }
    #endif
  #endif
  return grid;
}


