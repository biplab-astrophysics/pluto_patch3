#include "pluto.h"

#if GEOMETRY == CARTESIAN

#ifndef NpreNU
  #define NpreNU  4
#endif
#ifndef NpostNU
  #define NpostNU  4
#endif

#ifndef MAX_V_CYCLE_NU
  #define MAX_V_CYCLE_NU  100
#endif

/* *************************************************************** */
void MultigridSolverNU(double ***S, double ***phi, MGData *mg, double tol)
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

  double res_root = 1.0, res, resK, tolK = 1.e-12;
  double src_coff;
  int    m, itrK;
  int    np_max = 0;

  DIM_LOOP(i) np_max = MAX(np_max, grids[n_mglevels-1]->np_int_glob[i]);

  int    itrK_max = 3*np_max*(int)(-log(tolK));

  if (MG_KERNEL == MG_RKL){
    print("Error MultigridSolverNU(): MG_RKL as MG_KERNEL is not \
           supported yet in non-uniform muligrid method\n");
    QUIT_PLUTO(1);
  }
  
  #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    DefineBoundary(levels[0]->source,
                   grids[0],
                   levels[0]->boundary);
  #endif
  
  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    levels[0]->sT = CalculateMeanSource(levels[0]->source,
                                        grids[0]);
  #endif
  
  BoundaryReconstructNU(levels[0]->sol,
                        levels[0]->boundary,
                        grids[0]);
  
  double omega, src_coeff;
  int cycle;  
  
  cycle = 0;
  while (res_root > tol){
    for (m=0; m<NpreNU; m++){
      #if MG_SMOOTHER == MG_GS
        res_root = MG_GaussSeidelSolverNU(levels[0]->sol,
                                          levels[0]->source,
                                          levels[0]->sT,
                                          grids[0],
                                          levels[0]->boundary,
                                          4.*CONST_PI);
      #endif
      #if MG_SMOOTHER == MG_SOR
         omega = 1. + (levels[0]->omegaSOR - 1.) * (double) (cycle)/(double)(1.+cycle);
         res_root = MG_SORSolverNU(levels[0]->sol,
                                   levels[0]->source,
                                   levels[0]->sT,
                                   grids[0],
                                   levels[0]->boundary,
                                   omega, 4.*CONST_PI);
      #endif
    }
    
    for (l=1; l<n_mglevels; l++){
      if (l == 1) src_coeff = 4.*CONST_PI; else src_coeff = 1.;
      
      CalculateResidualNU(levels[l-1]->sol,
                          levels[l-1]->source,
                          levels[l-1]->sT,
                          levels[l]->prev_defect,
                          levels[l-1]->grid, src_coeff);
                       
      RestrictionNU(levels[l]->source,
                    levels[l]->prev_defect,
                    grids[l],
                    levels[l-1]->grid);
      
      ResetArray3D(levels[l]->sol,
                   grids[l]->np_tot[IDIR],
                   grids[l]->np_tot[JDIR],
                   grids[l]->np_tot[KDIR], double);
      
      if (l == n_mglevels - 1){
        resK = 1.;
        itrK = 0;
        while (resK > tolK){
          #if MG_KERNEL == MG_GS
            resK = MG_GaussSeidelSolverNU(levels[l]->sol,
                                          levels[l]->source,
                                          levels[l]->sT,
                                          grids[l],
                                          levels[l]->boundary, 1.);
          #endif
          #if MG_KERNEL == MG_SOR
            resK = MG_SORSolverNU(levels[l]->sol,
                                  levels[l]->source,
                                  levels[l]->sT,
                                  grids[l],
                                  levels[l]->boundary,
                                  levels[l]->omegaSOR, 1.);
          #endif
          itrK++;
          if (itrK > itrK_max){ 
            print("%d, %.7e\n",itrK, resK);
            print("Maximum number of iteration at the coarsest level exceeds\n");
            break;
          }
        }
      }else{
        for (m=0; m<NpreNU; m++){
          #if MG_SMOOTHER == MG_GS
            res = MG_GaussSeidelSolverNU(levels[l]->sol,
                                         levels[l]->source,
                                         levels[l]->sT,
                                         grids[l],
                                         levels[l]->boundary, 1.);
          #endif
          #if MG_SMOOTHER == MG_SOR
            omega = 1. + (levels[l]->omegaSOR - 1.) * (double) (cycle)/(double)(1.+cycle);
            res = MG_SORSolverNU(levels[l]->sol,
                                 levels[l]->source,
                                 levels[l]->sT,
                                 grids[l],
                                 levels[l]->boundary,
                                 omega, 1.);
          #endif
        }
      }
    }
    
    
    for (l = n_mglevels - 2; l>0; l--){
      ProlongationNU(levels[l]->curr_error,
                     levels[l+1]->sol,
                     grids[l],
                     grids[l+1]);

      CorrectSolution(levels[l]->sol,
                      levels[l]->curr_error,
                      grids[l]);
      
      for (m=0; m<NpostNU; m++){
        #if MG_SMOOTHER == MG_GS
          res = MG_GaussSeidelSolverNU(levels[l]->sol,
                                       levels[l]->source,
                                       levels[l]->sT,
                                       grids[l],
                                       levels[l]->boundary, 1.);
        #endif
        #if MG_SMOOTHER == MG_SOR
          omega = 1. + (levels[l]->omegaSOR - 1.) * (double) (cycle)/(double)(1.+cycle);
          res = MG_SORSolverNU(levels[l]->sol,
                               levels[l]->source,
                               levels[l]->sT,
                               grids[l],
                               levels[l]->boundary,
                               omega, 1.);
        #endif
      }
    } // end of upstrok
   
    
    ProlongationNU(levels[0]->curr_error,
                   levels[1]->sol,
                   grids[0],
                   grids[1]);
                   
    CorrectSolution(levels[0]->sol,
                    levels[0]->curr_error,
                    grids[0]);
        
    for (m=0; m<NpostNU; m++){
      #if MG_SMOOTHER == MG_GS
        res_root = MG_GaussSeidelSolverNU(levels[0]->sol,
                                          levels[0]->source,
                                          levels[0]->sT,
                                          grids[0],
                                          levels[0]->boundary,
                                          4.*CONST_PI);
      #endif
      #if MG_SMOOTHER == MG_SOR
        omega = 1. + (levels[0]->omegaSOR - 1.) * (double) (cycle)/(double)(1.+cycle);
        res = MG_SORSolverNU(levels[0]->sol,
                             levels[0]->source,
                             levels[0]->sT,
                             grids[0],
                             levels[0]->boundary,
                             omega, 4.*CONST_PI);
      #endif
    }
    
    cycle++;

    if (isnan(res_root)){
      printLog("Error MultigridSolverNU(): The residual is NaN.\n \
             Can not solve Poisson equation with current SOR configuration.\n \
             Try lowering omegaSOR value.\n");
      QUIT_PLUTO(1);
    }

    if (cycle>MAX_V_CYCLE_NU){
      if (prank==0) print("res = %.5e, tol = %.5e\n",res_root,tol);
      printLog("Maximum number of V-cycle exceeded.\n");
      QUIT_PLUTO(1);
    }
  }

  #if (SHOW_POISSON_NORM)
    #ifndef PARALLEL
      printf("step %ld: V-cycle = %d, residual = %.10e\n", g_stepNumber,cycle,res_root);
    #else
      if (prank == 0) printf("step %ld: V-cycle = %d, residual = %.10e\n", g_stepNumber,cycle,res_root);
    #endif
  #endif  

  BoundaryReconstructNU(levels[0]->sol,
                        levels[0]->boundary,
                        grids[0]);
  
  #ifdef PARALLEL
    BExchange3D((char *) (levels[0]->sol)[0][0],
                          MPI_DOUBLE,
                          grids[0]);
  #endif
  
  /* update the solution to phi */
  for (k=KBEG-gp; k<=KEND+gp; k++){
    for (j=JBEG-gp; j<=JEND+gp; j++){
      for (i=IBEG-gp; i<=IEND+gp; i++){
        phi[k][j][i] = levels[0]->sol[k-KBEG+gp][j-JBEG+gp][i-IBEG+gp];
      }
    }
  }// ened of update
}

#endif
