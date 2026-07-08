/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Main Iterative Multigrid Solver for gravity.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "pluto.h"

#if GEOMETRY == CARTESIAN
  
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

/* *************************************************************** */
void MultigridSolver(double ***S, double ***phi, MGData *mg, double tol)
/*!
 ***************************************************************** */
{  
  int i, j, k, l, iside;
  MGGrid *grd;

  int n_mglevels   = mg->mg_nlevel;
  MGLevel **levels = mg->mg_levels;
  MGGrid  **grids  = mg->mg_grids;
  
  for (l=0; l<n_mglevels; l++){
    ResetArray3D(levels[l]->sol,
                 grids[l]->np_tot[IDIR],
                 grids[l]->np_tot[JDIR],
                 grids[l]->np_tot[KDIR], double);

    ResetArray3D(levels[l]->source,
                 grids[l]->np_tot[IDIR],
                 grids[l]->np_tot[JDIR],
                 grids[l]->np_tot[KDIR], double);
                                   
    for (iside = 0; iside<2; iside++){
      ResetArray2D(levels[l]->boundary.xbound[iside],
                   grids[l]->np_tot[JDIR],
                   grids[l]->np_tot[KDIR], double);

      ResetArray2D(levels[l]->boundary.ybound[iside],
                   grids[l]->np_tot[IDIR],
                   grids[l]->np_tot[KDIR], double);

      ResetArray2D(levels[l]->boundary.zbound[iside],
                   grids[l]->np_tot[IDIR],
                   grids[l]->np_tot[JDIR], double);
    }
  }
  
  int gp = grids[0]->gp;
  
  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      for (i=IBEG; i<=IEND; i++){
        #if (SELF_GRAV || \
            ((PARTICLES == PARTICLES_SINK) && \
             (GAS_TO_SINK_FORCE || \
             (SINK_TYPE == CLUSTER))))
          levels[0]->sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = phi[k][j][i];
        #endif
        #if (SOLVE_POISSON == YES)
          levels[0]->sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = 0.0;
        #endif
        levels[0]->source[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp] = S[k][j][i];
      }
    }
  }

  double res_root = 1.0, res, resc, tolK = 1.e-10;
  double src_coff;
  int    m, itr=0, itrc;
  int    itrc_max = CalculateMaxIter(grids[n_mglevels-1],-log10(tolK));
    

  #if (MG_KERNEL == MG_RKL)
    grd = grids[n_mglevels-1];
    #if S_TYPE == STAT
      #ifndef sK
        int sK = s_optimal3D(grd->np_int_glob[IDIR]+2,
                             grd->np_int_glob[JDIR]+2,
                             grd->np_int_glob[KDIR]+2,
                             grd->dx[IDIR][grd->lbeg[IDIR]],
                             grd->dx[JDIR][grd->lbeg[JDIR]],
                             grd->dx[KDIR][grd->lbeg[KDIR]],
                             -log10(tolK));
        itrc_max = (int) ((double)itrc_max/(double)sK);
      #endif
    #endif
    #if S_TYPE == ACC
      int *s_arr = s_array3D(grd->np_int_glob[IDIR]+2,
                             grd->np_int_glob[JDIR]+2,
                             grd->np_int_glob[KDIR]+2,
                             grd->dx[IDIR][grd->lbeg[IDIR]],
                             grd->dx[JDIR][grd->lbeg[JDIR]],
                             grd->dx[KDIR][grd->lbeg[KDIR]]);
      int s_range = s_arr[0];
      itrc_max = (int) ((double)itrc_max/(double)s_arr[s_range-1]) + 
                 MAX(MAX(grd->np_int_glob[IDIR],
                         grd->np_int_glob[JDIR]),
                         grd->np_int_glob[KDIR]);
    #endif
  #endif  
  

  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    DefineBoundary(levels[0]->source,
                   grids[0],
                   levels[0]->boundary);
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    levels[0]->sT = CalculateMeanSource(levels[0]->source,grids[0]);
  #endif
  
  BoundaryReconstruct(levels[0]->sol,
                      levels[0]->boundary,
                      grids[0]);

  while (res_root>tol){
    for (m=0; m<Npre; m++){
      #if (MG_SMOOTHER == MG_GS)
        res_root = MG_GaussSeidelSolver(levels[0]->sol,
                                        levels[0]->source,
                                        levels[0]->sT,
                                        grids[0],
                                        levels[0]->boundary,
                                        4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_JACOBI)
        res_root = MG_JacobiSolver(levels[0]->sol,
                                   levels[0]->source,
                                   levels[0]->sT,
                                   grids[0],
                                   levels[0]->boundary,
                                   4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_SOR)
        res_root = MG_SORSolver(levels[0]->sol,
                                levels[0]->source,
                                levels[0]->sT,
                                grids[0],
                                levels[0]->boundary,
                                4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_RKL)
        res_root = MG_RKLSolver(levels[0]->sol,
                                levels[0]->source,
                                levels[0]->sT,
                                sI, grids[0],
                                levels[0]->boundary,
                                4.*CONST_PI);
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

      CalculateResidual(levels[l-1]->sol,
                        levels[l-1]->source,
                        levels[l-1]->sT,
                        levels[l]->prev_defect,
                        grids[l-1],
                        src_coff);

      Restriction(levels[l]->source,
                  levels[l]->prev_defect,
                  grids[l],
                  grids[l-1]);
      
      #if (GRAV_BOUNDARY == GRAV_PERIODIC)
        levels[l]->sT = CalculateMeanSource(levels[l]->source,
                                           grids[l]);
      #endif

      ResetArray3D(levels[l]->sol,
                   grids[l]->np_tot[IDIR],
                   grids[l]->np_tot[JDIR],
                   grids[l]->np_tot[KDIR], double);

      if (l == n_mglevels-1){
        resc = 1.0;
        itrc = 0;

        #if ((MG_KERNEL == MG_RKL) && (S_TYPE == ACC))
          int itr_num = 0;
        #endif

        while (resc>tolK){
          #if (MG_KERNEL == MG_JACOBI)
            resc = MG_JacobiSolver(levels[l]->sol,
                                   levels[l]->source,
                                   levels[l]->sT,
                                   grids[l],
                                   levels[l]->boundary, 1.);
          #elif (MG_KERNEL == MG_GS)
            resc = MG_GaussSeidelSolver(levels[l]->sol,
                                        levels[l]->source,
                                        levels[l]->sT,
                                        grids[l],
                                        levels[l]->boundary, 1.);
          #elif (MG_KERNEL == MG_SOR)
            resc = MG_SORSolver(levels[l]->sol,
                                levels[l]->source,
                                levels[l]->sT,
                                grids[l],
                                levels[l]->boundary, 1.);
          #elif (MG_KERNEL == MG_RKL)
            #if (S_TYPE == STAT)
              resc = MG_RKLSolver(levels[l]->sol,
                                  levels[l]->source,
                                  levels[l]->sT,
                                  sK, grids[l],
                                  levels[l]->boundary, 1.);
            #elif (S_TYPE == ACC)
              resc = MG_RKLSolver(levels[l]->sol,
                                  levels[l]->source,
                                  levels[l]->sT,
                                  s_arr[itr_num+1],
                                  grids[l],
                                  levels[l]->boundary, 1.);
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
            print("Exceeded maximum number of iteration (%d) at %d^th V-cycle.\n \
                   Terminating the iteration at the coarsest grid and continuing \
                   with the current solution.\n",itrc_max,itr);
            #endif
            break;
          }
        }
      }
      else{
        for (m=0; m<Npre; m++){
          #if (MG_SMOOTHER == MG_GS)
            res = MG_GaussSeidelSolver(levels[l]->sol,
                                       levels[l]->source,
                                       levels[l]->sT,
                                       grids[l],
                                       levels[l]->boundary, 1.);
          #elif (MG_SMOOTHER == MG_JACOBI)
            res = MG_JacobiSolver(levels[l]->sol,
                                  levels[l]->source,
                                  levels[l]->sT,
                                  grids[l],
                                  levels[l]->boundary, 1.);
          #elif (MG_SMOOTHER == MG_SOR)
            res = MG_SORSolver(levels[l]->sol,
                               levels[l]->source,
                               levels[l]->sT,
                               grids[l],
                               levels[l]->boundary, 1.);
          #elif (MG_SMOOTHER == MG_RKL)
            res = MG_RKLSolver(levels[l]->sol,
                               levels[l]->source,
                               levels[l]->sT,
                               sI, grids[l],
                               levels[l]->boundary, 1.);
          #endif
        }
      }
    }
    for (l=n_mglevels-2; l>0; l--){
      Prolongation(levels[l]->curr_error,
                   levels[l+1]->sol,
                   grids[l],
                   grids[l+1]);

      CorrectSolution(levels[l]->sol,
                      levels[l]->curr_error,
                      grids[l]);

      for (m=0; m<Npost; m++){

        #if (MG_SMOOTHER == MG_GS)
          res = MG_GaussSeidelSolver(levels[l]->sol,
                                     levels[l]->source,
                                     levels[l]->sT,
                                     grids[l],
                                     levels[l]->boundary, 1.);
        #elif (MG_SMOOTHER == MG_JACOBI)
          res = MG_JacobiSolver(levels[l]->sol,
                                levels[l]->source,
                                levels[l]->sT,
                                grids[l],
                                levels[l]->boundary, 1.);
        #elif (MG_SMOOTHER == MG_SOR)
          res = MG_SORSolver(levels[l]->sol,
                             levels[l]->source,
                             levels[l]->sT,
                             grids[l],
                             levels[l]->boundary, 1.);
        #elif (MG_SMOOTHER == MG_RKL)
          res = MG_RKLSolver(levels[l]->sol,
                             levels[l]->source,
                             levels[l]->sT,
                             sP, grids[l],
                             levels[l]->boundary, 1.);
        #endif
      }
      
    }
    Prolongation(levels[0]->curr_error,
                 levels[1]->sol,
                 grids[0],
                 grids[1]);

    CorrectSolution(levels[0]->sol,
                    levels[0]->curr_error,
                    grids[0]);

    for (m=0; m<Npost; m++){
      #if (MG_SMOOTHER == MG_GS)
        res_root = MG_GaussSeidelSolver(levels[0]->sol,
                                        levels[0]->source,
                                        levels[0]->sT,
                                        grids[0],
                                        levels[0]->boundary,
                                        4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_JACOBI)
        res_root = MG_JacobiSolver(levels[0]->sol,
                                   levels[0]->source,
                                   levels[0]->sT,
                                   grids[0],
                                   levels[0]->boundary,
                                   4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_SOR)
        res_root = MG_SORSolver(levels[0]->sol,
                                levels[0]->source,
                                levels[0]->sT,
                                grids[0],
                                levels[0]->boundary,
                                4.*CONST_PI);
      #elif (MG_SMOOTHER == MG_RKL)
        res_root = MG_RKLSolver(levels[0]->sol,
                                levels[0]->source,
                                levels[0]->sT, sI,
                                grids[0],
                                levels[0]->boundary,
                                4.*CONST_PI);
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
      if (prank == 0) printf("V-cycle = %d, residual = %.10e\n",itr,res_root);
    #endif
  #endif
  
  BoundaryReconstruct(levels[0]->sol, levels[0]->boundary, grids[0]);
  #ifdef PARALLEL
  BExchange3D((char *) (levels[0]->sol)[0][0],
                        MPI_DOUBLE,
                        grids[0]);
  #endif

  #if ((MG_KERNEL == MG_RKL) && (S_TYPE == ACC))
    FreeArray1D((void *) s_arr);
  #endif


  for (k=KBEG-gp; k<=KEND+gp; k++){
    for (j=JBEG-gp; j<=JEND+gp; j++){
      for (i=IBEG-gp; i<=IEND+gp; i++){
        phi[k][j][i] = levels[0]->sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp];
      }
    }
  }
}

#endif







