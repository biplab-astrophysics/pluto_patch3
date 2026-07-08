/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Utilities for gravity solver.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "pluto.h"

#if (SELF_GRAV || SOLVE_POISSON || \
   ((PARTICLES == PARTICLES_SINK) && \
    (GAS_TO_SINK_FORCE || \
    (SINK_TYPE == CLUSTER))))

/* *************************************************************** */
void InitializeGravitySolver(Data *d, Grid *grid, cmdLine *cmd_line)
/*!
 ***************************************************************** */
{
  int n_mg_levels, l;
  g_poisson_tol = POISSON_EPS;

  #ifdef PARALLEL
    #if GEOMETRY != CARTESIAN
      Init_MPI_FFTW_COMPLEX_type();
    #endif
  #endif

  d->mg = (MGData *)malloc(sizeof(MGData));
  MGData *mg = d->mg;
  #if (GEOMETRY == CARTESIAN && (GRAV_SOLVER == MULTIGRID) ||\
      GEOMETRY != CARTESIAN)

    //check multigrid configuration,
    //i.e., np == power of 2 and nproc == power of 2
    CheckMultigridConfiguration(grid);

    #ifdef MG_LEVEL_NUM
      n_mg_levels = mg->mg_nlevel = MG_LEVEL_NUM;
    #else
      n_mg_levels = mg->mg_nlevel = FindMaximumLevelNumber(grid);
    #endif
    for (l=0; l<n_mg_levels; l++){
      mg->mg_grids[l]  = (MGGrid *)malloc(sizeof(MGGrid));
      mg->mg_levels[l] = (MGLevel *)malloc(sizeof(MGLevel));
    }
    MakeMGGrids(mg->mg_grids, mg->mg_nlevel, grid);
    InitMGLevels(mg->mg_levels, mg->mg_grids, mg->mg_nlevel);

    mg->base_grid = malloc(sizeof(MGGrid));
    MakeSingleGrid(mg->base_grid, grid);
  #else
    mg->base_grid = malloc(sizeof(MGGrid));
    MakeSingleGrid(mg->base_grid, grid);
  #endif

  #if GEOMETRY != CARTESIAN
    d->gbc              = (GravBC*) malloc (sizeof(GravBC));
    d->gbc->surf_charge = (Charge *)malloc(sizeof(Charge));
    d->gbc->gf          = (GreensFunction *)malloc(sizeof(GreensFunction));
    InitGreensFunction(mg->base_grid, d->gbc->gf);
    InitSurfaceCharge(mg->base_grid, d->gbc->surf_charge);
  #endif

  #if GEOMETRY == SPHERICAL
    InitSphericalGravity(mg->base_grid, d->gbc->gf, cmd_line);
  #endif
  #if GEOMETRY == POLAR
    InitPolarGravity(mg->base_grid, d->gbc->gf, cmd_line);
  #endif
}

/* *************************************************************** */
void FinalizeGravitySolver(Data *d)
/*!
 ***************************************************************** */
{
  int l;
  MGData *mg = d->mg;
  #if ((GEOMETRY == CARTESIAN && GRAV_SOLVER == MULTIGRID) ||\
    (GEOMETRY != CARTESIAN))
    for (l=0; l<mg->mg_nlevel; l++){
      FreeMGGrid(mg->mg_grids[l]);
      FreeMGLevel(mg->mg_levels[l]);
    }
  #endif

  #if GEOMETRY != CARTESIAN
    FreeSurfaceCharge(mg->base_grid, d->gbc->surf_charge);
    FreeGreensFunction(mg->base_grid, d->gbc->gf);
    free(d->gbc);
  #endif

  #if GEOMETRY == SPHERICAL
    FinalizeSphericalGravity(mg->base_grid);
  #endif
  FreeMGGrid(mg->base_grid);
  free(mg);
}
#endif

/* *************************************************************** */
void RestartGravity(Data *d, Grid *grid)
/*!
 ***************************************************************** */
{
  #if GEOMETRY == CARTESIAN
    RestartGravityCart(d, grid);
  #endif
}

/* *************************************************************** */
double CalculateMeanSource(double ***S, MGGrid *grid)
/*!
 ***************************************************************** */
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

/* *************************************************************** */
double CalculateOmegaSOR(MGGrid *grid)
/*!
 ***************************************************************** */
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

