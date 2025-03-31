/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Main Iterative Multigrid Solver for gravity.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "pluto.h"

  
#ifndef Npre
  #define Npre  2
#endif
#ifndef Npost
  #define Npost  1
#endif

#if MG_SMOOTHER == MG_RKL
  #ifndef sI
    #define sI 16
  #endif
  #ifndef sP
    #define sP 16
  #endif
#endif

#ifndef MAX_V_CYCLE
  #define MAX_V_CYCLE 30
#endif


void MultigridSolver(double ***S, double ***phi, Grid *grd, LEVEL_INFO *levels, int n_mglevels, double tol)
{  
  int i, j, k, l, iside;
  int rank;
  #ifdef PARALLEL
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  #endif
  
  for (l=0; l<n_mglevels; l++){
    ResetArray3D(levels[l].sol, levels[l].grid->np_tot[IDIR], 
                                levels[l].grid->np_tot[JDIR], 
                                levels[l].grid->np_tot[KDIR], double);
    ResetArray3D(levels[l].source, levels[l].grid->np_tot[IDIR], 
                                   levels[l].grid->np_tot[JDIR], 
                                   levels[l].grid->np_tot[KDIR], double);
                                   
    for (iside = 0; iside<2; iside++){
      ResetArray2D(levels[l].boundary.xbound[iside], 
                   levels[l].grid->np_tot[JDIR],
                   levels[l].grid->np_tot[KDIR], double);

      ResetArray2D(levels[l].boundary.ybound[iside], 
                   levels[l].grid->np_tot[IDIR], 
                   levels[l].grid->np_tot[KDIR], double);

      ResetArray2D(levels[l].boundary.zbound[iside], 
                   levels[l].grid->np_tot[IDIR], 
                   levels[l].grid->np_tot[JDIR], double);
    }
  }
  
  int gp = levels[0].grid->gp;
  
  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        #if (SELF_GRAV || \
            ((PARTICLES == PARTICLES_SINK) && \
            ((ACTIVE_SINK && GAS_TO_SINK_FORCE) || \
            (SINK_TYPE == CLUSTER))))
          levels[0].sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = phi[k][j][i];
        #endif
        #if (SOLVE_POISSON == YES)
          levels[0].sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = 0.0;
        #endif
        levels[0].source[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = S[k][j][i];
      }
    }
  }

  double res_root = 1.0, res, resc, tolK = 1.e-10;
  double ***root_error, ***prev_defect, ***cur_error;
  double src_coff;
  int    m, itr=0, itrc;
  int    itrc_max = CalculateMaxIter(levels[n_mglevels-1].grid,-log10(tolK));
    

  #if (MG_KERNEL == MG_RKL)
    #if S_TYPE == STAT
      #ifndef sK
        int sK = s_optimal3D(levels[n_mglevels-1].grid->np_int_glob[IDIR]+2,
                             levels[n_mglevels-1].grid->np_int_glob[JDIR]+2,
                             levels[n_mglevels-1].grid->np_int_glob[KDIR]+2,
                             levels[n_mglevels-1].grid->dx[IDIR][levels[0].grid->lbeg[IDIR]],
                             levels[n_mglevels-1].grid->dx[JDIR][levels[0].grid->lbeg[JDIR]],
                             levels[n_mglevels-1].grid->dx[KDIR][levels[0].grid->lbeg[KDIR]],
                             -log10(tolK));
        itrc_max = (int) ((double)itrc_max/(double)sK);
      #endif
    #endif
    #if S_TYPE == ACC
      int *s_arr = s_array3D(levels[n_mglevels-1].grid->np_int_glob[IDIR]+2,
                             levels[n_mglevels-1].grid->np_int_glob[JDIR]+2,
                             levels[n_mglevels-1].grid->np_int_glob[KDIR]+2,
                             levels[n_mglevels-1].grid->dx[IDIR][levels[0].grid->lbeg[IDIR]],
                             levels[n_mglevels-1].grid->dx[JDIR][levels[0].grid->lbeg[JDIR]],
                             levels[n_mglevels-1].grid->dx[KDIR][levels[0].grid->lbeg[KDIR]]);
      int s_range = s_arr[0];
      itrc_max = (int) ((double)itrc_max/(double)s_arr[s_range-1]) + 
                 MAX(MAX(levels[n_mglevels-1].grid->np_int_glob[IDIR],
                         levels[n_mglevels-1].grid->np_int_glob[JDIR]),
                         levels[n_mglevels-1].grid->np_int_glob[KDIR]);
    #endif
  #endif  
  
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    DefineBoundary(levels[0].source, levels[0].grid, levels[0].boundary);
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    levels[0].sT = Calculate_sT(levels[0].source,levels[0].grid);
  #endif
  
  BoundaryReconstruct(levels[0].sol, levels[0].boundary, levels[0].grid);
  
  root_error = ARRAY_3D(levels[0].grid->np_tot[KDIR],
                        levels[0].grid->np_tot[JDIR],
                        levels[0].grid->np_tot[IDIR], double);
                        
  ResetArray3D(root_error, levels[0].grid->np_tot[IDIR], 
                           levels[0].grid->np_tot[JDIR], 
                           levels[0].grid->np_tot[KDIR], double);

  while (res_root>tol){
    for (m=0; m<Npre; m++){
      #if (MG_SMOOTHER == MG_GS)
        res_root = MG_GaussSeidelSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_JACOBI)
        res_root = MG_JacobiSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_SOR)
        res_root = MG_SORSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_RKL)
        res_root = MG_RKLSolver(levels[0].sol, levels[0].source, levels[0].sT, sI, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #endif
    
      #ifdef PARALLEL
        MPI_Allreduce(MPI_IN_PLACE, &res_root, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      #endif
    }
    
    for (l=1; l<n_mglevels; l++){
      if (l==1){
        src_coff = 4.*CONST_PI;
      }else{
        src_coff = 1.;
      }

      prev_defect = ARRAY_3D(levels[l-1].grid->np_tot[KDIR], levels[l-1].grid->np_tot[JDIR], levels[l-1].grid->np_tot[IDIR], double);

      CalculateResidual(levels[l-1].sol, levels[l-1].source, levels[l-1].sT, prev_defect, levels[l-1].grid, src_coff);
      Restriction(levels[l].source, prev_defect, levels[l].grid, levels[l-1].grid);
      
      #if (GRAV_BOUNDARY == GRAV_PERIODIC)
        levels[l].sT = Calculate_sT(levels[l].source,levels[l].grid);
      #endif
      
      FreeArray3D((void ***) prev_defect);

      ResetArray3D(levels[l].sol, levels[l].grid->np_tot[IDIR], 
                                  levels[l].grid->np_tot[JDIR], 
                                  levels[l].grid->np_tot[KDIR], double);
    
      if (l == n_mglevels-1){
        resc = 1.0;
        itrc = 0;
        
        #if ((MG_KERNEL == MG_RKL) && (S_TYPE == ACC))
          int itr_num = 0;
        #endif
      
        while (resc>tolK){
          #if (MG_KERNEL == MG_JACOBI)
            resc = MG_JacobiSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_KERNEL == MG_GS)
            resc = MG_GaussSeidelSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_KERNEL == MG_SOR)
            resc = MG_SORSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_KERNEL == MG_RKL)
            #if (S_TYPE == STAT)
              resc = MG_RKLSolver(levels[l].sol, levels[l].source, levels[l].sT, sK, levels[l].grid, levels[l].boundary, 1.);
            #elif (S_TYPE == ACC)
              resc = MG_RKLSolver(levels[l].sol, levels[l].source, levels[l].sT, s_arr[itr_num+1], levels[l].grid, levels[l].boundary, 1.);
              itr_num++;
              if (itr_num > s_range-1) itr_num = s_range-1;
            #endif
          #endif
                  
          #ifdef PARALLEL
            MPI_Allreduce(MPI_IN_PLACE, &resc, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
          #endif
          itrc++;

          if (itrc>itrc_max){
            #if (DEBUG)
            print("Exceeded maximum number of iteration (%d) at %d^th V-cycle.\n Terminating the iteration at the coarsest grid and continuing with the current solution.\n",itrc_max,itr);
            #endif
            break;
          }
        }
      }
      else{
        for (m=0; m<Npre; m++){
          #if (MG_SMOOTHER == MG_GS)
            res = MG_GaussSeidelSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_SMOOTHER == MG_JACOBI)
            res = MG_JacobiSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_SMOOTHER == MG_SOR)
            res = MG_SORSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
          #elif (MG_SMOOTHER == MG_RKL)
            res = MG_RKLSolver(levels[l].sol, levels[l].source, levels[l].sT, sI, levels[l].grid, levels[l].boundary, 1.);
          #endif      
        }
      } 
    }   
    for (l=n_mglevels-2; l>0; l--){
      cur_error = ARRAY_3D(levels[l].grid->np_tot[KDIR], levels[l].grid->np_tot[JDIR], levels[l].grid->np_tot[IDIR], double); 
      
      ResetArray3D(cur_error, levels[l].grid->np_tot[IDIR], 
                            levels[l].grid->np_tot[JDIR], 
                            levels[l].grid->np_tot[KDIR], double);
      
      Prolongation(cur_error, levels[l+1].sol, levels[l].grid, levels[l+1].grid);
      CorrectSolution(levels[l].sol, cur_error, levels[l].grid);
      
      FreeArray3D((void ***) cur_error);

      for (m=0; m<Npost; m++){

        #if (MG_SMOOTHER == MG_GS)
          res = MG_GaussSeidelSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);  
        #elif (MG_SMOOTHER == MG_JACOBI)
          res = MG_JacobiSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
        #elif (MG_SMOOTHER == MG_SOR)
          res = MG_SORSolver(levels[l].sol, levels[l].source, levels[l].sT, levels[l].grid, levels[l].boundary, 1.);
        #elif (MG_SMOOTHER == MG_RKL)
          res = MG_RKLSolver(levels[l].sol, levels[l].source, levels[l].sT, sP, levels[l].grid, levels[l].boundary, 1.);
        #endif
      }
      
    }
    Prolongation(root_error, levels[1].sol, levels[0].grid, levels[1].grid);
    CorrectSolution(levels[0].sol, root_error, levels[0].grid);

    for (m=0; m<Npost; m++){

      #if (MG_SMOOTHER == MG_GS)
        res_root = MG_GaussSeidelSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_JACOBI)
        res_root = MG_JacobiSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_SOR)
        res_root = MG_SORSolver(levels[0].sol, levels[0].source, levels[0].sT, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_RKL)
        res_root = MG_RKLSolver(levels[0].sol, levels[0].source, levels[0].sT, sI, levels[0].grid, levels[0].boundary, 4.*CONST_PI);
      #endif
      
      #ifdef PARALLEL
        MPI_Allreduce(MPI_IN_PLACE, &res_root, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      #endif
      
    }
    itr++;
    if (itr>MAX_V_CYCLE){
      if (prank==0) printf("res = %.5e, tol = %.5e\n",res_root,tol);
      print("Maximum number of V-cycle exceeded.\n");
      QUIT_PLUTO(1);
    }
  }
  #if (SHOW_POISSON_NORM)
    #ifndef PARALLEL
      printf("V-cycle = %d, residual = %.10e\n",itr,res_root);
    #else
      if (rank == 0) printf("V-cycle = %d, residual = %.10e\n",itr,res_root);
    #endif
  #endif
  
  BoundaryReconstruct(levels[0].sol, levels[0].boundary, levels[0].grid);
  #ifdef PARALLEL
    BoundaryExchange3D(levels[0].grid, levels[0].grid->l_nbr, levels[0].grid->r_nbr , MPI_DOUBLE, (char *) (levels[0].sol)[0][0], levels[0].grid->comm);
  #endif
  
  FreeArray3D((void ***) root_error);
  #if ((MG_KERNEL == MG_RKL) && (S_TYPE == ACC))
    FreeArray1D((void *) s_arr);
  #endif

  for (k=KBEG-gp; k<=KEND+gp; k++){
    for (j=JBEG-gp; j<=JEND+gp; j++){
      for (i=IBEG-gp; i<=IEND+gp; i++){
        phi[k][j][i] = levels[0].sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp];
      }
    }
  }
}








