#include "pluto.h"

/* *************************************************************** */
void SingleGridSolver(double ***S, double ***pot,
                      Grid *grd, MGGrid *grid, double tol)
/*!
 ***************************************************************** */
{
  int i, j, k, l;
  
  int gp = grid->gp;
  
  double ***phi = ARRAY_3D(grid->np_tot[KDIR], 
                           grid->np_tot[JDIR], 
                           grid->np_tot[IDIR], double);
  double ***rho = ARRAY_3D(grid->np_tot[KDIR], 
                           grid->np_tot[JDIR], 
                           grid->np_tot[IDIR], double);
  
  ResetArray3D(phi, grid->np_tot[IDIR], 
                    grid->np_tot[JDIR], 
                    grid->np_tot[KDIR], double);
  ResetArray3D(rho, grid->np_tot[IDIR], 
                    grid->np_tot[JDIR], 
                    grid->np_tot[KDIR], double);
  
  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        #if (SELF_GRAV || \
            ((PARTICLES == PARTICLES_SINK) && \
            (GAS_TO_SINK_FORCE || \
            (SINK_TYPE == CLUSTER))))
          phi[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = pot[k][j][i];
        #endif
        #if (SOLVE_POISSON == YES)
          phi[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = 0.0;
        #endif
        rho[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = S[k][j][i];
        
      }
    }
  }

  double res=1.0;
  int NX1_glob = grid->np_int_glob[IDIR];
  int NX2_glob = grid->np_int_glob[JDIR];
  int NX3_glob = grid->np_int_glob[KDIR];
  
  int ibeg = grid->lbeg[IDIR], iend = grid->lend[IDIR];
  int jbeg = grid->lbeg[JDIR], jend = grid->lend[JDIR];
  int kbeg = grid->lbeg[KDIR], kend = grid->lend[KDIR];
  
  double sT = 0.;
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    sT = CalculateMeanSource(rho, grid);
  #endif
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    UpdateMultipoleBoundary(phi, rho, grid);
  #endif

  int rank=0;
  #ifdef PARALLEL
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  #endif
  
  #if (GRAV_SOLVER == M_RKL)
    int s;
    double ***Y_m1  = ARRAY_3D(grid->np_tot[KDIR], 
                               grid->np_tot[JDIR], 
                               grid->np_tot[IDIR], double);
    double ***Y_m2  = ARRAY_3D(grid->np_tot[KDIR], 
                              grid->np_tot[JDIR], 
                              grid->np_tot[IDIR], double);
    double ***MY_0  = ARRAY_3D(grid->np_tot[KDIR], 
                               grid->np_tot[JDIR], 
                               grid->np_tot[IDIR], double);
    double ***MY_m1 = ARRAY_3D(grid->np_tot[KDIR], 
                               grid->np_tot[JDIR], 
                               grid->np_tot[IDIR], double);
    
    UpdateBoundary(phi,Y_m1, grid);
    UpdateBoundary(phi,Y_m2, grid);
    
    #if (S_TYPE == STAT)
      s = s_optimal3D(NX1_glob+2, 
                      NX2_glob+2, 
                      NX3_glob+2, 
                      grid->dx[IDIR][ibeg], 
                      grid->dx[JDIR][jbeg], 
                      grid->dx[KDIR][kbeg], 
                      -log10(tol));
    #endif
    
    #if (S_TYPE == ACC)
      int *s_arr  = s_array3D(NX1_glob+2, 
                              NX2_glob+2, 
                              NX3_glob+2, 
                              grid->dx[IDIR][ibeg], 
                              grid->dx[JDIR][jbeg], 
                              grid->dx[KDIR][kbeg]);
      int s_range = s_arr[0];
      int itr_num = 0;
    #endif
    
  #endif

  #if (GRAV_SOLVER == M_SOR)
    double dx1 = grid->dx[IDIR][ibeg];
    double dx2 = grid->dx[JDIR][jbeg];
    double dx3 = grid->dx[KDIR][kbeg];
    
    double dt    = 1./((1./(dx1*dx1)) + (1./(dx2*dx2) + 1./(dx3*dx3)));
    double rho_J = dt*(cos(CONST_PI/(NX1_glob+1))/(dx1*dx1)
                      + cos(CONST_PI/(NX2_glob+1))/(dx2*dx2)
                      + cos(CONST_PI/(NX3_glob+1))/(dx3*dx3));
    double omega = 2./(1.+sqrt(1.- (rho_J*rho_J)));
  #endif
  
  int itr = 0;
  
  while (res>tol){

    #if (GRAV_SOLVER == M_JACOBI)
      res = Jacobi3D(phi, rho, sT, grid);
    #endif
    #if (GRAV_SOLVER == M_GS)
      res = GaussSeidel3D(phi, rho, sT, grid);
    #endif
    #if (GRAV_SOLVER == M_SOR)
      res = SOR3D(phi, rho, sT, grid, &omega);
    #endif
    #if (GRAV_SOLVER == M_RKL)
      #if (S_TYPE == ACC)
        s = s_arr[itr_num+1];
        itr_num+=1;
        if (itr_num > s_range-1) itr_num = s_range-1;
      #endif
      res = RKL3D(phi, Y_m1, Y_m2, MY_0, MY_m1, rho, sT, s, grid);
    #endif
    
    #if (GRAV_SOLVER == M_RKL)
      itr += s;
    #else
      itr+=1;
    #endif
    
    #ifdef PARALLEL
      MPI_Allreduce(MPI_IN_PLACE, &res, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    #endif
  }
  #if (SHOW_POISSON_NORM)
    #ifndef PARALLEL
      printf("Iteration = %d, residual = %.10e\n", itr,res);
    #else
      if (rank==0) printf("Iteration = %d, residual = %.10e\n", itr,res);
    #endif
  #endif
  #if (GRAV_SOLVER == M_RKL)
    FreeArray3D((void ***) Y_m1);
    FreeArray3D((void ***) Y_m2);
    FreeArray3D((void ***) MY_0);
    FreeArray3D((void ***) MY_m1);
  #endif
  
  #ifdef PARALLEL
    BExchange3D((char *) phi[0][0], MPI_DOUBLE, grid);
  #endif
  
  #if GRAV_BOUNDARY == GRAV_ISOLATED
    FillGhostSingleGrid(phi,grid);
  #endif
  #if GRAV_BOUNDARY == GRAV_PERIODIC
    int par_dim[3] = {0,0,0};
    
    #ifdef PARALLEL
      DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
                 par_dim[1] = grid->nproc[JDIR] > 1;  ,
                 par_dim[2] = grid->nproc[KDIR] > 1;)
    #endif
    UpdatePeriodicBoundary(phi, par_dim, grid);
  #endif
  
  for (k=KBEG-gp; k<=KEND+gp; k++){
    for (j=JBEG-gp; j<=JEND+gp; j++){
      for (i=IBEG-gp; i<=IEND+gp; i++){
        pot[k][j][i] = phi[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp];
      }
    }
  }
  
  FreeArray3D((void ***) phi);
  FreeArray3D((void ***) rho);
}
