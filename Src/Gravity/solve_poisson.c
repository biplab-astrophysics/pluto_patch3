#include "pluto.h"


#if (SELF_GRAV || ((PARTICLES == PARTICLES_SINK) && (GAS_TO_SINK_FORCE)))

/* *************************************************************** */
void SolvePoisson(Data *d, double ***rho, double ***u, Grid *grid)
/*!
 ***************************************************************** */
{
  #if GEOMETRY == CARTESIAN
    #if (!defined GRAV_SOLVER || GRAV_SOLVER == MULTIGRID)
      if (g_time >= g_GravityStartTime){ /* solver only when g_time is greater
                                          than g_GravityStartTime */
        if (d->mg->mg_grids[0]->uniform){ /* if grid is uniform globally */
          MultigridSolver(rho, u, d->mg, g_poisson_tol);

        }else{ /* for non-unoform grid */
          MultigridSolverNU(rho, u, d->mg, g_poisson_tol);
        }
    }
    #else
      if (g_time >= g_GravityStartTime){
        SingleGridSolver(rho, u, d, g_poisson_tol);
      }
    #endif
  #elif GEOMETRY == SPHERICAL
    if (g_time >= g_GravityStartTime){
      SolvePoissonSpherical(rho, u, d, g_poisson_tol);
    }
  #elif GEOMETRY == POLAR
    if (g_time >= g_GravityStartTime){
      SolvePoissonPolar(rho, u, d, g_poisson_tol);
    }
  #endif
}
#endif
