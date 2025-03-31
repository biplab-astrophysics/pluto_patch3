/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Different functions needed for multigrid method.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */
#include "pluto.h"


#if (SELF_GRAV || SOLVE_POISSON || \
    ((PARTICLES == PARTICLES_SINK) && \
    ((ACTIVE_SINK && GAS_TO_SINK_FORCE) || \
    (SINK_TYPE == CLUSTER))))
    
void InitializeGravitySolver(Grid *grid)
{
  #ifdef POISSON_EPS
    g_poisson_tol = POISSON_EPS;
  #else
    g_poisson_tol = 1.0e-8;
  #endif
  
  #if GRAV_SOLVER == MULTIGRID
    #ifdef MG_LEVEL_NUM
      g_mg_nlevel = MG_LEVEL_NUM;
    #else
      g_mg_nlevel = FindMaximumLevelNumber(grid);
    #endif
    g_mg_grids  = MakeMGGrids(grid, g_mg_nlevel);
    g_mg_levels = SetLevelInfo(g_mg_grids, g_mg_nlevel);
  #else
    g_sg_grid = MakeSingleGrid(grid);
  #endif
}
#endif

int FindMaximumLevelNumber(Grid *grd)
{
  int Nx = grd->np_int[IDIR];
  int Ny = grd->np_int[JDIR];
  int Nz = grd->np_int[KDIR];
  
  int Nx_glob = grd->np_int_glob[IDIR];
  int Ny_glob = grd->np_int_glob[JDIR];
  int Nz_glob = grd->np_int_glob[KDIR];
  
  int N_glob_min = MIN(MIN(Nx_glob,Ny_glob),Nz_glob);

  int rank=0;
  #ifdef PARALLEL
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  #endif
  
  int n_mglevels;
  
  int n_mglevels_x = 1, n_mglevels_y = 1, n_mglevels_z = 1;
  int Nx_c, Ny_c, Nz_c, Nmin_c, nproc_max;
    
  while ((Nx/(int)pow(2,n_mglevels_x)) % 2 == 0) n_mglevels_x++;
  while ((Ny/(int)pow(2,n_mglevels_y)) % 2 == 0) n_mglevels_y++;
  while ((Nz/(int)pow(2,n_mglevels_z)) % 2 == 0) n_mglevels_z++;
    
  n_mglevels = MIN(MIN(n_mglevels_x,n_mglevels_y),n_mglevels_z);

  #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &n_mglevels, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  #endif
  
  return n_mglevels;
}

MGGrid *MakeMGGrids(Grid *grd, int n_mglevels)
{
  int i, j, k, l, idim;
  int g_nx, g_ny, g_nz, l_nx, l_ny, l_nz;
  int rank;
  int gp;
  int ibeg, iend;
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  
  gp = MAX(grd->nghost[0],MAX(grd->nghost[1],grd->nghost[2]));
  

  MGGrid *grids = (MGGrid*)malloc(n_mglevels*sizeof(MGGrid));

  int Nx_glob = grd->np_int_glob[IDIR];
  int Ny_glob = grd->np_int_glob[JDIR];
  int Nz_glob = grd->np_int_glob[KDIR];
  int uniform = 1;

  for (l=0; l<n_mglevels; l++){
    for (idim=0; idim<3; idim++){
      grids[l].lbound[idim] = grd->lbound[idim];
      grids[l].rbound[idim] = grd->rbound[idim];
      grids[l].nproc[idim]  = grd->nproc[idim];
      grids[l].coord[idim] = grd->rank_coord[idim];
      
      if (grd->uniform[idim] == 1){
        uniform *= 1;
      }else{
        uniform *= 0;
      }
    }
    grids[l].uniform = uniform;
    
    grids[l].gp = gp;
    
    dlmin_loc = 1.e99;
    if (l==0){
      for (idim=0; idim<3; idim++){
        grids[l].np_int_glob[idim] = grd->np_int_glob[idim];
        grids[l].np_tot_glob[idim] = grids[l].np_int_glob[idim] + 2*gp;
        
        grids[l].np_int[idim]  = grd->np_int[idim];
        grids[l].np_tot[idim]  = grids[l].np_int[idim] + 2*gp;
        
        grids[l].lbeg[idim]    = gp;
        grids[l].lend[idim]    = gp + grids[l].np_int[idim] -1;
        
        grids[l].x[idim]  = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].xl[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].xr[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].dx[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
        
        for (i=grd->lbeg[idim]-gp; i<=grd->lend[idim]+gp; i++){
          grids[l].x[idim][i-grd->lbeg[idim]+gp]  = grd->x[idim][i];
          grids[l].xl[idim][i-grd->lbeg[idim]+gp] = grd->xl[idim][i];
          grids[l].xr[idim][i-grd->lbeg[idim]+gp] = grd->xr[idim][i];
          grids[l].dx[idim][i-grd->lbeg[idim]+gp] = grd->dx[idim][i];
        }
        
        dxmin_loc = 1.e99;
        /* If not uniform calculate the forward and backward difference */
        if (!grids[l].uniform){
          grids[l].dxp[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
          grids[l].dxm[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
          
          for (i=grids[l].lbeg[idim]; i<=grids[l].lend[idim]; i++){
            grids[l].dxp[idim][i] = grids[l].x[idim][i+1] - grids[l].x[idim][i];
            grids[l].dxm[idim][i] = grids[l].x[idim][i] - grids[l].x[idim][i-1];
            dxmin_loc = MIN(dxmin_loc,MIN(grids[l].dxp[idim][i],grids[l].dxm[idim][i]));
          }
          /* calculate the minimum spacing of the grid for each dim*/
          dxmin_glob = dxmin_loc;
          #ifdef PARALLEL
          MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
          #endif
          grids[l].dxmin[idim] = dxmin_glob;
          
          dlmin_loc = MIN(dlmin_loc, dxmin_glob); 
        }
      }
      /* calculate the global min spacing */
      dlmin_glob = dlmin_loc;
      #ifdef PARLLEL
      MPI_Allreduce(&dlmin_loc, &dlmin_glob,1,MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grids[l].dlmin = dlmin_glob;
      
      grids[l].dV = ARRAY_3D(grids[l].np_tot[KDIR],
                             grids[l].np_tot[JDIR],
                             grids[l].np_tot[IDIR], double);
      for (k=grids[l].lbeg[KDIR]; k<=grids[l].lend[KDIR]; k++){
        for (j=grids[l].lbeg[JDIR]; j<=grids[l].lend[JDIR]; j++){
          for (i=grids[l].lbeg[IDIR]; i<=grids[l].lend[IDIR]; i++){
            grids[l].dV[k][j][i] = grids[l].dx[0][i]*grids[l].dx[1][j]*grids[l].dx[2][k];
          }
        }
      }
    }
    else{
      dlmin_loc = 1e99;
      
      for (idim=0; idim<3; idim++){
        grids[l].np_int_glob[idim]    = (grids[l-1].np_int_glob[idim])/2;
        grids[l].np_tot_glob[idim] = grids[l].np_int_glob[idim] + 2*gp;
        
        grids[l].np_int[idim] = (grids[l-1].np_int[idim])/2;
        grids[l].np_tot[idim] = grids[l].np_int[idim] + 2*gp;
        
        ibeg = grids[l].lbeg[idim]    = gp;
        iend = grids[l].lend[idim]    = gp + grids[l].np_int[idim] - 1;
        
        
        grids[l].x[idim]   = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].xl[idim]  = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].xr[idim]  = ARRAY_1D(grids[l].np_tot[idim], double);
        grids[l].dx[idim]  = ARRAY_1D(grids[l].np_tot[idim], double);
        
        int fi = grids[l-1].lbeg[idim];
        for (i=grids[l].lbeg[idim]; i<= grids[l].lend[idim]; i++){
          grids[l].xl[idim][i] = grids[l-1].xl[idim][fi];
          grids[l].xr[idim][i] = grids[l-1].xr[idim][fi+1];
          grids[l].dx[idim][i] = grids[l].xr[idim][i] - grids[l].xl[idim][i];
          grids[l].x[idim][i] = 0.5*(grids[l].xl[idim][i] + grids[l].xr[idim][i]);
          fi +=2 ;
        }
        
        /* now set the boundary values */
        for (i=0; i<gp; i++){
          grids[l].dx[idim][i] = grids[l].dx[idim][ibeg];
          grids[l].xl[idim][i] = grids[l].xl[idim][ibeg] - (double)(gp - i)*grids[l].dx[idim][ibeg];
          grids[l].xr[idim][i] = grids[l].xl[idim][i] + grids[l].dx[idim][ibeg];
          grids[l].x[idim][i] = 0.5*(grids[l].xl[idim][i] + grids[l].xr[idim][i]);

          grids[l].dx[idim][iend+i+1] = grids[l].dx[idim][iend];
          grids[l].xl[idim][iend+i+1] = grids[l].xl[idim][iend] + (double)(i + 1)*grids[l].dx[idim][iend];
          grids[l].xr[idim][iend+i+1] = grids[l].xl[idim][iend] + (double)(i + 2)*grids[l].dx[idim][iend];
          grids[l].x[idim][iend+i+1] = 0.5*(grids[l].xl[idim][iend+i+1] + grids[l].xr[idim][iend+i+1]);
        }

        /* If not uniform calculate the forward and backward difference */
        if (!grids[l].uniform){
          dxmin_loc = 1e99;
          grids[l].dxp[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
          grids[l].dxm[idim] = ARRAY_1D(grids[l].np_tot[idim], double);
          
          for (i=grids[l].lbeg[idim]; i<=grids[l].lend[idim]; i++){
            grids[l].dxp[idim][i] = grids[l].x[idim][i+1] - grids[l].x[idim][i];
            grids[l].dxm[idim][i] = grids[l].x[idim][i] - grids[l].x[idim][i-1];
            dxmin_loc = MIN(dxmin_loc, MIN(grids[l].dxp[idim][i],grids[l].dxm[idim][i]));
          }
          dxmin_glob = dxmin_loc;
          #ifdef PARALLEL
          MPI_Allreduce(&dxmin_loc,&dxmin_glob,1,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD);
          #endif
          grids[l].dxmin[idim] = dxmin_glob;
          dlmin_loc = MIN(dlmin_loc, dxmin_glob);        
        }
        dlmin_glob = dlmin_loc;
        #ifdef PARALLEL
        MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        #endif
        grids[l].dlmin = dlmin_glob;

      }
      /* calculate volume */
      grids[l].dV = ARRAY_3D(grids[l].np_tot[KDIR],
                             grids[l].np_tot[JDIR],
                             grids[l].np_tot[IDIR], double);
                             
      for (k=grids[l].lbeg[KDIR]; k<=grids[l].lend[KDIR]; k++){
        for (j=grids[l].lbeg[JDIR]; j<=grids[l].lend[JDIR]; j++){
          for (i=grids[l].lbeg[IDIR]; i<=grids[l].lend[IDIR]; i++){
            grids[l].dV[k][j][i] = grids[l].dx[0][i]*grids[l].dx[1][j]*grids[l].dx[2][k];
          }
        }
      }    
    
    }
    
    #ifdef PARALLEL
      MPI_Comm_rank(MPI_COMM_WORLD, &rank);
      
      grids[l].rank = rank;
      
      
      MPI_Comm comm;
      AL_Get_comm(SZ, &comm);
      grids[l].comm = comm;
      
      MPI_Comm cartcomm;
      AL_Get_cart_comm(SZ, &cartcomm);
      grids[l].cartcomm = cartcomm;
      
      grids[l].l_nbr = ARRAY_1D(3, int);
      grids[l].r_nbr = ARRAY_1D(3, int);
      
      AL_Get_nleft(SZ, grids[l].l_nbr);
      AL_Get_nright(SZ, grids[l].r_nbr);
      
      #if (GRAV_BOUNDARY == GRAV_PERIODIC)
        int left_rank, right_rank;
        int left_coord[3], right_coord[3];

        for (idim=0; idim<3; idim++){
          if (grids[l].lbound[idim] != 0){
            for (j=0; j<3; j++){
              left_coord[j] = grids[l].coord[j];
            }
            left_coord[idim] = grids[l].nproc[idim]-1;
          
            MPI_Cart_rank(cartcomm,left_coord,&left_rank);
            grids[l].l_nbr[idim] = left_rank;
          }
          
          if (grids[l].rbound[idim] != 0){
            for (j=0; j<3; j++){
              right_coord[j] = grids[l].coord[j];
            }
            right_coord[idim] = 0;
          
            MPI_Cart_rank(cartcomm,right_coord,&right_rank);
            grids[l].r_nbr[idim] = right_rank;       
          }
        }
      #endif
      
      #if (GRAV_BOUNDARY == GRAV_ISOLATED)
        for (idim=0; idim<3; idim++){
          if (grids[l].coord[idim] == 0){
            grids[l].l_nbr[idim] = -2;
          }
          if (grids[l].coord[idim] == grids[l].nproc[idim] -1){
            grids[l].r_nbr[idim] = -2;
          }
        }
      #endif
    #endif
  }
  return grids;
}

LEVEL_INFO *SetLevelInfo(MGGrid *grids, int n_mglevels)
{
  int l, iside;
  LEVEL_INFO *levels = (LEVEL_INFO*)malloc(n_mglevels*sizeof(LEVEL_INFO));

  for (l=0; l<n_mglevels; l++){
    levels[l].grid = &grids[l];
    
    levels[l].sol    = ARRAY_3D(grids[l].np_tot[KDIR], 
                                grids[l].np_tot[JDIR], 
                                grids[l].np_tot[IDIR], double);
    levels[l].source = ARRAY_3D(grids[l].np_tot[KDIR], 
                                grids[l].np_tot[JDIR], 
                                grids[l].np_tot[IDIR], double);
    
    for (iside = 0; iside<2; iside++){
      levels[l].boundary.xbound[iside] = ARRAY_2D(grids[l].np_tot[KDIR], 
                                                  grids[l].np_tot[JDIR], double);
      levels[l].boundary.ybound[iside] = ARRAY_2D(grids[l].np_tot[KDIR], 
                                                  grids[l].np_tot[IDIR], double);
      levels[l].boundary.zbound[iside] = ARRAY_2D(grids[l].np_tot[JDIR], 
                                                  grids[l].np_tot[IDIR], double);
    }
    
    levels[l].sT = 0.0;
    
    if (!levels[l].grid->uniform){
      levels[l].omegaSOR = CalculateOmegaSOR(levels[l].grid);
    }
    
  }

  return levels;
}

double CalculateOmegaSOR(MGGrid *grid)
{
  double dxmin, dymin, dzmin, rhoJ, delta;
  int nx1_eff, nx2_eff, nx3_eff;
  
  dxmin = grid->dxmin[IDIR];
  dymin = grid->dxmin[JDIR];
  dzmin = grid->dxmin[KDIR];
  
  double domLength_x = g_domEnd[IDIR] - g_domBeg[IDIR];
  double domLength_y = g_domEnd[JDIR] - g_domBeg[JDIR];
  double domLength_z = g_domEnd[KDIR] - g_domBeg[KDIR];
    
  nx1_eff = (int)(domLength_x/dxmin);
  nx2_eff = (int)(domLength_y/dymin);
  nx3_eff = (int)(domLength_z/dzmin);
    
  delta = 1./(1./POW2(dxmin) + (1./POW2(dymin)) + (1./POW2(dzmin)));
    
  rhoJ = delta*((cos(CONST_PI/(nx1_eff))/POW2(dxmin)) + 
                (cos(CONST_PI/(nx2_eff))/POW2(dymin)) + 
                (cos(CONST_PI/(nx3_eff))/POW2(dzmin)));

  double omega = 1.775/(1.+sqrt(1.-POW2(rhoJ)));

  return omega;
}


void FreeLevelInfo(LEVEL_INFO level)
{
  int iside;
  
  FreeArray3D((void ***)level.sol);
  FreeArray3D((void ***)level.source);
  
  for (iside=0; iside<2; iside++){
    FreeArray2D((void **) level.boundary.xbound[iside]);
    FreeArray2D((void **) level.boundary.ybound[iside]);
    FreeArray2D((void **) level.boundary.zbound[iside]);
  }
}

void FreeMGGrid(MGGrid *grid)
{
  int idim;
  for (idim=0; idim<3; idim++){
    FreeArray1D((void *) grid->x[idim]);
    FreeArray1D((void *) grid->xl[idim]);
    FreeArray1D((void *) grid->xr[idim]);
    FreeArray1D((void *) grid->dx[idim]);
    if (!grid->uniform){
      FreeArray1D((void *) grid->dxp[idim]);
      FreeArray1D((void *) grid->dxm[idim]);
    }
  }
  FreeArray3D((void ***) grid->dV);
}

double Calculate_sT(double ***S, MGGrid *grid)
{
  int    i,j,k;
  double dx, dy, dz;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];

  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  double ***dvol = grid->dV;
  double s = 0.;
  double vol = 0.;
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        s += S[k][j][i]*dvol[k][j][i];
        vol += dvol[k][j][i];
      }
    }
  }
  
  #ifdef PARALLEL
    MPI_Comm comm = grid->comm;
    MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,&vol,1,MPI_DOUBLE,MPI_SUM,comm);
  #endif
  
  return s/vol;
}

int CalculateMaxIter(MGGrid *grid, double d)
{
  int nx = grid->np_int_glob[IDIR];
  int ny = grid->np_int_glob[JDIR];
  int nz = grid->np_int_glob[KDIR];
  
  int J = MAX(MAX(nx,ny),nz);
  int iter_max = (int) (4.*d*(double) J);
  return iter_max;
}

void FillGhost(double ***u, MGGrid *grid)
{
  int i,j,k;
  
  int gp = grid->gp;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  int *cords = grid->coord;
  int *nproc = grid->nproc;
  
  int *lbound = grid->lbound;
  int *rbound = grid->rbound;
  
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    if (lbound[IDIR] != 0){  
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = -u[k][j][ibeg];
        }
      }
    }
    
    if (rbound[IDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][iend+1] = -u[k][j][iend];
        }
      }
    }
    
    if (lbound[JDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = -u[k][jbeg][i];
        }
      }
    }
    
    if (rbound[JDIR] != 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jend+1][i] = -u[k][jend][i];
        }
      }
    }
    
    if (lbound[KDIR] != 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = -u[kbeg][j][i];
        }
      }
    }
    
    if (lbound[KDIR] != 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kend+1][j][i] = -u[kend][j][i];
        }
      }
    }
    
    if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0)){
      for (k=kbeg; k<=kend; k++) u[k][jbeg-1][ibeg-1] = u[k][jbeg][ibeg];
    }
    if ((lbound[IDIR] !=0) && (rbound[JDIR] != 0)){
      for (k=kbeg; k<=kend; k++) u[k][jend+1][ibeg-1] = u[k][jend][ibeg];
    }
    if ((lbound[IDIR] != 0) && (lbound[KDIR] != 0)){
      for (j=jbeg; j<=jend; j++) u[kbeg-1][j][ibeg-1] = u[kbeg][j][ibeg];
    }
    if ((lbound[IDIR] != 0) && (rbound[KDIR] != 0)){
      for (j=jbeg; j<=jend; j++) u[kend+1][j][ibeg-1] = u[kend][j][ibeg];
    }
    
    if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0)){
      for (k=kbeg; k<=kend; k++) u[k][jbeg-1][iend+1] = u[k][jbeg][iend];
    }
    if ((rbound[IDIR] !=0) && (rbound[JDIR] != 0)){
      for (k=kbeg; k<=kend; k++) u[k][jend+1][iend+1] = u[k][jend][iend];
    }
    if ((rbound[IDIR] != 0) && (lbound[KDIR] != 0)){
      for (j=jbeg; j<=jend; j++) u[kbeg-1][j][iend+1] = u[kbeg][j][iend];
    }
    if ((rbound[IDIR] != 0) && (rbound[KDIR] != 0)){
      for (j=jbeg; j<=jend; j++) u[kend+1][j][iend+1] = u[kend][j][iend];
    }
    
    
    if ((lbound[JDIR] !=0) && (lbound[KDIR] !=0)){
      for (i=ibeg; i<=iend; i++) u[kbeg-1][jbeg-1][i] = u[kbeg][jbeg][i];
    }
    if ((lbound[JDIR] !=0) && (rbound[KDIR] !=0)){
      for (i=ibeg; i<=iend; i++) u[kbeg+1][jbeg-1][i] = u[kend][jbeg][i];
    }
    if ((rbound[JDIR] !=0) && (lbound[KDIR] !=0)){
      for (i=ibeg; i<=iend; i++) u[kbeg-1][jend+1][i] = u[kbeg][jend][i];
    }
    if ((rbound[JDIR] !=0) && (rbound[KDIR] !=0)){
      for (i=ibeg; i<=iend; i++) u[kend+1][jend+1][i] = u[kend][jend][i];
    }
    
    if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jbeg-1][ibeg-1] = -u[kbeg][jbeg][ibeg];
    if ((lbound[IDIR] !=0) && (rbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jend+1][ibeg-1] = -u[kbeg][jend][ibeg];
    if ((lbound[IDIR] !=0) && (lbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jbeg-1][ibeg-1] = -u[kend][jbeg][ibeg];
    if ((lbound[IDIR] !=0) && (rbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jend+1][ibeg-1] = -u[kend][jend][ibeg];
    
    if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jbeg-1][iend+1] = -u[kbeg][jbeg][iend];
    if ((rbound[IDIR] !=0) && (rbound[JDIR] !=0) && (lbound[KDIR] !=0)) u[kbeg-1][jend+1][iend+1] = -u[kbeg][jend][iend];
    if ((rbound[IDIR] !=0) && (lbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jbeg-1][iend+1] = -u[kend][jbeg][iend];
    if ((rbound[IDIR] !=0) && (rbound[JDIR] !=0) && (rbound[KDIR] !=0)) u[kend+1][jend+1][iend+1] = -u[kend][jend][iend];
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    int  par_dim[3] = {0, 0, 0};
    
    DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
               par_dim[1] = grid->nproc[JDIR] > 1;  ,
               par_dim[2] = grid->nproc[KDIR] > 1;)
    
    if (par_dim[IDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (j=jbeg; j<=jend; j++){
          u[k][j][ibeg-1] = u[k][j][iend];
          u[k][j][iend+1] = u[k][j][ibeg];
        }
      }
    }
    if (par_dim[JDIR] == 0){
      for (k=kbeg; k<=kend; k++){
        for (i=ibeg; i<=iend; i++){
          u[k][jbeg-1][i] = u[k][jend][i];
          u[k][jend+1][i] = u[k][jbeg][i];
        }
      }
    }
    if(par_dim[KDIR] == 0){
      for (j=jbeg; j<=jend; j++){
        for (i=ibeg; i<=iend; i++){
          u[kbeg-1][j][i] = u[kend][j][i];
          u[kend+1][j][i] = u[kbeg][j][i];
        }
      }
    }
    
    if ((par_dim[IDIR] == 0) && (par_dim[JDIR] == 0)){
      for (k=kbeg; k<=kend; k++){
        u[k][jbeg-1][ibeg-1] = u[k][jend][iend];
        u[k][jbeg-1][iend+1] = u[k][jend][ibeg];
        u[k][jend+1][ibeg-1] = u[k][jbeg][iend];
        u[k][jend+1][iend+1] = u[k][jbeg][ibeg];
      }
    }
    if((par_dim[IDIR] ==0) && (par_dim[KDIR] == 0)){
      for (j=jbeg; j<=jend; j++){
        u[kbeg-1][j][ibeg-1] = u[kend][j][iend];
        u[kbeg-1][j][iend+1] = u[kend][j][ibeg];
        u[kend+1][j][ibeg-1] = u[kbeg][j][iend];
        u[kend+1][j][iend+1] = u[kbeg][j][ibeg];
      }
    }
    if ((par_dim[JDIR]==0) && (par_dim[KDIR]==0)){
      for (i=ibeg; i<=iend; i++){
        u[kbeg-1][jbeg-1][i] = u[kend][jend][i];
        u[kbeg-1][jend+1][i] = u[kend][jbeg][i];
        u[kend+1][jbeg-1][i] = u[kbeg][jend][i];
        u[kend+1][jend+1][i] = u[kbeg][jbeg][i];
      }
    }
    
    if ((par_dim[IDIR]==0) && (par_dim[JDIR]==0) && (par_dim[KDIR]==0)){
      u[kbeg-1][jbeg-1][ibeg-1] = u[kend][jend][iend];
      u[kbeg-1][jend+1][ibeg-1] = u[kend][jbeg][iend];
      u[kbeg-1][jbeg-1][iend+1] = u[kend][jend][ibeg];
      u[kbeg-1][jend+1][iend+1] = u[kend][jbeg][ibeg];
      
      u[kend+1][jbeg-1][ibeg-1] = u[kbeg][jend][iend];
      u[kend+1][jend+1][ibeg-1] = u[kbeg][jbeg][iend];
      u[kend+1][jbeg-1][iend+1] = u[kbeg][jend][ibeg];
      u[kend+1][jend+1][iend+1] = u[kbeg][jbeg][ibeg];
    }
    
  #endif
  
}

void Restriction(double ***uc, double ***uf, MGGrid *gridc, MGGrid *gridf)
{
  int i, j, k;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];
  
  #ifdef PARALLEL 
    MPI_Comm comm = gridf->comm;
    int *l_nbr    = gridf->l_nbr;
    int *r_nbr    = gridf->r_nbr;
  
    BoundaryExchange3D(gridf, l_nbr, r_nbr , MPI_DOUBLE, (char *) uf[0][0], comm);
  #endif
  
  int fi, fj, fk;  

  fk=kbegf;
  for (k=kbegc; k<=kendc; k++, fk+=2){
    fj=jbegf;
    for (j=jbegc; j<=jendc; j++, fj+=2){
      fi=ibegf;
      for (i=ibegc; i<=iendc; i++, fi+=2){
        uc[k][j][i] = (1./8.)*(uf[fk][fj][fi] + uf[fk][fj][fi+1] + uf[fk][fj+1][fi] + uf[fk][fj+1][fi+1]
                               + uf[fk+1][fj][fi] + uf[fk+1][fj][fi+1] + uf[fk+1][fj+1][fi] + uf[fk+1][fj+1][fi+1]);
      }
    }
  }
}

void Prolongation(double ***uf, double ***uc, MGGrid *gridf, MGGrid *gridc)
{
  int i, j, k;
  
  int ibegc = gridc->lbeg[IDIR], iendc = gridc->lend[IDIR];
  int jbegc = gridc->lbeg[JDIR], jendc = gridc->lend[JDIR];
  int kbegc = gridc->lbeg[KDIR], kendc = gridc->lend[KDIR];
  
  int ibegf = gridf->lbeg[IDIR], iendf = gridf->lend[IDIR];
  int jbegf = gridf->lbeg[JDIR], jendf = gridf->lend[JDIR];
  int kbegf = gridf->lbeg[KDIR], kendf = gridf->lend[KDIR];
  
  #ifdef PARALLEL
    MPI_Comm comm = gridc->comm;
    int *l_nbr    = gridc->l_nbr;
    int *r_nbr    = gridc->r_nbr;
  
    BoundaryExchange3D(gridc, l_nbr, r_nbr, MPI_DOUBLE, (char *) uc[0][0], comm);
  #endif
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    FillGhost(uc, gridc);
  #endif
  
  int ci, cj, ck;
  ck=kbegc-1;
  for (k=kbegf-1; k<=kendf+1; k+=2, ck++){
    cj=jbegc-1;
    for (j=jbegf-1; j<=jendf+1; j+=2, cj++){
      ci=ibegc-1;
      for (i=ibegf-1; i<=iendf+1; i+=2, ci++){
      
        uf[k][j][i]       = (1./64.)*(27.*uc[ck][cj][ci] + 9.*uc[ck][cj][ci+1] + 9.*uc[ck][cj+1][ci] + 9.*uc[ck+1][cj][ci] + 3.*uc[ck][cj+1][ci+1] + 3.*uc[ck+1][cj][ci+1] + 3.*uc[ck+1][cj+1][ci] + uc[ck+1][cj+1][ci+1]);
        uf[k][j+1][i]     = (1./64.)*(27.*uc[ck][cj+1][ci] + 9.*uc[ck][cj][ci] + 9.*uc[ck][cj+1][ci+1] + 9.*uc[ck+1][cj+1][ci] + 3.*uc[ck][cj][ci+1] + 3.*uc[ck+1][cj][ci] + 3.*uc[ck+1][cj+1][ci+1] + uc[ck+1][cj][ci+1]) ;
        uf[k][j][i+1]     = (1./64.)*(27.*uc[ck][cj][ci+1] + 9.*uc[ck][cj][ci] + 9.*uc[ck][cj+1][ci+1] + 9.*uc[ck+1][cj][ci+1] + 3.*uc[ck][cj+1][ci] + 3.*uc[ck+1][cj][ci] + 3.*uc[ck+1][cj+1][ci+1] + uc[ck+1][cj+1][ci]) ;
        uf[k][j+1][i+1]   = (1./64.)*(27.*uc[ck][cj+1][ci+1] + 9.*uc[ck][cj][ci+1] + 9.*uc[ck][cj+1][ci] + 9.*uc[ck+1][cj+1][ci+1] + 3.*uc[ck][cj][ci] + 3.*uc[ck+1][cj][ci+1] + 3.*uc[ck+1][cj+1][ci] + uc[ck+1][cj][ci]) ;
        uf[k+1][j][i]     = (1./64.)*(27.*uc[ck+1][cj][ci] + 9.*uc[ck][cj][ci] + 9.*uc[ck+1][cj][ci+1] + 9.*uc[ck+1][cj+1][ci] + 3.*uc[ck][cj][ci+1] + 3.*uc[ck][cj+1][ci] + 3.*uc[ck+1][cj+1][ci+1] + uc[ck][cj+1][ci+1]);
        uf[k+1][j+1][i]   = (1./64.)*(27.*uc[ck+1][cj+1][ci] + 9.*uc[ck][cj+1][ci] + 9.*uc[ck+1][cj][ci] + 9.*uc[ck+1][cj+1][ci+1] + 3.*uc[ck][cj][ci] + 3.*uc[ck][cj+1][ci+1] + 3.*uc[ck+1][cj][ci+1] + uc[ck][cj][ci+1]);
        uf[k+1][j][i+1]   = (1./64.)*(27.*uc[ck+1][cj][ci+1] + 9.*uc[ck][cj][ci+1] + 9.*uc[ck+1][cj][ci] + 9.*uc[ck+1][cj+1][ci+1] + 3.*uc[ck][cj][ci] + 3.*uc[ck][cj+1][ci+1] + 3.*uc[ck+1][cj+1][ci] + uc[ck][cj+1][ci]);
        uf[k+1][j+1][i+1] = (1./64.)*(27*uc[ck+1][cj+1][ci+1] + 9.*uc[ck][cj+1][ci+1] + 9.*uc[ck+1][cj][ci+1] + 9.*uc[ck+1][cj+1][ci] + 3.*uc[ck][cj][ci+1] + 3.*uc[ck][cj+1][ci] + 3.*uc[ck+1][cj][ci] + uc[ck][cj][ci]);
      }
    }
  }
}

void CalculateResidual(double ***u, double ***S, double sT, double ***prev_defect, MGGrid *grid, double src_coff)
{
  int i, j, k;
  double dx, dy, dz, dx2, dy2, dz2;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  dx = grid->dx[IDIR][ibeg];
  dy = grid->dx[JDIR][jbeg];
  dz = grid->dx[KDIR][kbeg];
  
  dx2 = dx*dx;
  dy2 = dy*dy;
  dz2 = dz*dz;

  #ifdef PARALLEL
    MPI_Comm comm = grid->comm;
    int *l_nbr    = grid->l_nbr;
    int *r_nbr    = grid->r_nbr;
  
    BoundaryExchange3D(grid, l_nbr, r_nbr, MPI_DOUBLE, (char *) u[0][0], comm);  
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    FillGhost(u, grid);
  #endif

  ResetArray3D(prev_defect, grid->np_tot[IDIR], grid->np_tot[JDIR], grid->np_tot[KDIR], double);
  
  for (k=kbeg; k<=kend; k++){
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        prev_defect[k][j][i] = src_coff*(S[k][j][i]-sT) - (u[k][j][i+1] - 2.*u[k][j][i] + u[k][j][i-1])/(dx2)
                                    - (u[k][j+1][i] - 2.*u[k][j][i] + u[k][j-1][i])/(dy2)
                                    - (u[k+1][j][i] - 2.*u[k][j][i] + u[k-1][j][i])/(dz2);
      }
    }
  }
}

void CorrectSolution(double ***u, double ***v, MGGrid *grid)
{
  int i, j, k;
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  for (k=kbeg; k<=kend; k++){  
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        u[k][j][i] = u[k][j][i] + v[k][j][i];  
      }
    }
  }
}
