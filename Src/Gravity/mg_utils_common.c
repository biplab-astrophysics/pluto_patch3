#include "pluto.h"


/* ********************************************************************* */
int IsPowerOfTwo(int n)
/*!
 * Check if  given number is power of two.
 *
 * \param [in]  n   number
 *
 * \return  If the number is power of two, returns 1 else 0.
 *********************************************************************** */
{
  if (ceil(log2(n)) == floor(log2(n))){
    return 1;
  }else{
    return 0 ;
  }
}

/* ********************************************************************* */
void CheckMultigridConfiguration(Grid *grid)
/*!
 * Check the compatibility of the multigrid solver.
 *
 * \param [in]  grid  pointer to the PLUTO grid structure.
 *
 * \return  This function has no return type.
 *********************************************************************** */
{
  int Nx_glob, Ny_glob, Nz_glob;

  Nx_glob = grid->np_int_glob[IDIR];
  Ny_glob = grid->np_int_glob[JDIR];
  Nz_glob = grid->np_int_glob[KDIR];

  if (!IsPowerOfTwo(Nx_glob) &&
      !IsPowerOfTwo(Ny_glob) &&
      !IsPowerOfTwo(Nz_glob)){

    printLog("Multigrid only works if n1, n2, n3 are power of 2.\n");
    printLog("Either change the grid size or use a single grid solver.\n");
    QUIT_PLUTO(1);
  }

  if (!IsPowerOfTwo(g_nprocs)){
    printLog("Multigrid only works if number of processors is power of 2.\n");
    printLog("Either change nproc or use a single grid solver.\n");
    QUIT_PLUTO(1);
  }

}

/* *************************************************************** */
int FindMaximumLevelNumber(Grid *grid)
/*!
 ***************************************************************** */
{
  int idim;
  int nlevel[3];
  int maxlevel;

  int ndim;

  #if GEOMETRY == CARTESIAN
  ndim = 3;
  #else
  ndim = 2;
  #endif

  maxlevel = 1000;
  for (idim =0; idim<ndim; idim++){
    nlevel[idim] = 0;

    while (((int)((double)grid->np_int[idim]/pow(2.,(double) nlevel[idim]))) % 2 == 0){
      nlevel[idim]++;
    }
    maxlevel = MIN(maxlevel,nlevel[idim]);
  }
  #ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &maxlevel, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  #endif
  #if GEOMETRY == CARTESIAN
  return maxlevel;
  #endif

  // For spherical, it is found that the minimun number of cells per processor should be >8
  // for better scaling.
  for (idim=0; idim<2; idim++){
    while((int)((double)grid->np_int_glob[idim]/pow(2.,(double) maxlevel-1)) < 8){
      maxlevel--;
    }
  }

  return maxlevel;
}


/* *************************************************************** */
void InitMGLevels(MGLevel **levels, MGGrid **mg_grids, int mg_nlevel)
/*!
 ***************************************************************** */
{
  int l, iside;
  #if GEOMETRY == CARTESIAN
  for (l=0; l<mg_nlevel; l++){
    levels[l]->grid = mg_grids[l];

    levels[l]->sol    = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                mg_grids[l]->np_tot[JDIR],
                                mg_grids[l]->np_tot[IDIR], double);
    levels[l]->source = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                mg_grids[l]->np_tot[JDIR],
                                mg_grids[l]->np_tot[IDIR], double);

    for (iside = 0; iside<2; iside++){
      levels[l]->boundary.xbound[iside] = ARRAY_2D(mg_grids[l]->np_tot[KDIR],
                                                  mg_grids[l]->np_tot[JDIR], double);
      levels[l]->boundary.ybound[iside] = ARRAY_2D(mg_grids[l]->np_tot[KDIR],
                                                  mg_grids[l]->np_tot[IDIR], double);
      levels[l]->boundary.zbound[iside] = ARRAY_2D(mg_grids[l]->np_tot[JDIR],
                                                  mg_grids[l]->np_tot[IDIR], double);
    }

    if (l>0){
      levels[l]->prev_defect = ARRAY_3D(mg_grids[l-1]->np_tot[KDIR],
                                       mg_grids[l-1]->np_tot[JDIR],
                                       mg_grids[l-1]->np_tot[IDIR],
                                       double);
    }else{
      levels[l]->prev_defect = NULL;
    }
    if (l<mg_nlevel-1){
      levels[l]->curr_error = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                      mg_grids[l]->np_tot[JDIR],
                                      mg_grids[l]->np_tot[IDIR],
                                      double);
    }else{
      levels[l]->curr_error = NULL;
    }

    levels[l]->sT = 0.0;

    if (!levels[l]->grid->uniform){
      levels[l]->omegaSOR = CalculateOmegaSOR(levels[l]->grid);
    }

  }
  #else
  for (l=0; l<mg_nlevel; l++){
    levels[l]->grid = mg_grids[l];

    levels[l]->sol    = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                 mg_grids[l]->np_tot[JDIR],
                                 mg_grids[l]->np_tot[IDIR], dblcmplx);
    levels[l]->source = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                 mg_grids[l]->np_tot[JDIR],
                                 mg_grids[l]->np_tot[IDIR], dblcmplx);
    if (l>0){
      levels[l]->prev_defect = ARRAY_3D(mg_grids[l-1]->np_tot[KDIR],
                                        mg_grids[l-1]->np_tot[JDIR],
                                        mg_grids[l-1]->np_tot[IDIR],
                                        dblcmplx);
    }else{
      levels[l]->prev_defect = NULL;
    }
    if (l<mg_nlevel-1){
      levels[l]->curr_error = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                       mg_grids[l]->np_tot[JDIR],
                                       mg_grids[l]->np_tot[IDIR],
                                       dblcmplx);
    }else{
      levels[l]->curr_error = NULL;
    }
  }
  #endif
}


/* *************************************************************** */
void InitMGLevelsReal(MGLevelReal **levels, MGGrid **mg_grids, 
                     int mg_nlevel)
/*!
 ***************************************************************** */
{
  int l, iside;

  #if GEOMETRY != CARTESIAN
  for (l=0; l<mg_nlevel; l++){
    levels[l]->grid = mg_grids[l];

    levels[l]->sol    = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                 mg_grids[l]->np_tot[JDIR],
                                 mg_grids[l]->np_tot[IDIR], double);
    levels[l]->source = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                 mg_grids[l]->np_tot[JDIR],
                                 mg_grids[l]->np_tot[IDIR], double);

    levels[l]->bc_inn = ARRAY_2D(mg_grids[l]->np_tot[KDIR],
                                 mg_grids[l]->np_tot[JDIR], double);
    ResetArray2D(levels[l]->bc_inn,
                 mg_grids[l]->np_tot[JDIR],
                 mg_grids[l]->np_tot[KDIR],
                 double);

    if (l>0){
      levels[l]->prev_defect = ARRAY_3D(mg_grids[l-1]->np_tot[KDIR],
                                        mg_grids[l-1]->np_tot[JDIR],
                                        mg_grids[l-1]->np_tot[IDIR],
                                        double);
    }else{
      levels[l]->prev_defect = NULL;
    }
    if (l<mg_nlevel-1){
      levels[l]->curr_error = ARRAY_3D(mg_grids[l]->np_tot[KDIR],
                                       mg_grids[l]->np_tot[JDIR],
                                       mg_grids[l]->np_tot[IDIR],
                                       double);
    }else{
      levels[l]->curr_error = NULL;
    }
  }
  #endif
}


/* *************************************************************** */
void FreeMGLevel(MGLevel *level)
/*!
 ***************************************************************** */
{
  int iside;
  #if GEOMETRY == CARTESIAN
  FreeArray3D((void ***)level->sol);
  FreeArray3D((void ***)level->source);

  if (level->prev_defect != NULL){
    FreeArray3D((void ***) level->prev_defect);
  }
  if (level->curr_error != NULL){
    FreeArray3D((void ***) level->curr_error);
  }

  for (iside=0; iside<2; iside++){
    FreeArray2D((void **) level->boundary.xbound[iside]);
    FreeArray2D((void **) level->boundary.ybound[iside]);
    FreeArray2D((void **) level->boundary.zbound[iside]);
  }
  #else
  FreeArray3D((void ***) level->sol);
  FreeArray3D((void ***) level->source);

  if (level->prev_defect != NULL){
    FreeArray3D((void ***) level->prev_defect);
  }
  if (level->curr_error != NULL){
    FreeArray3D((void ***) level->curr_error);
  }

  #endif
  free(level);
}

/* *************************************************************** */
void FreeMGLevelReal(MGLevelReal *level)
/*!
 ***************************************************************** */
{
  int iside;
  FreeArray2D((void **) level->sol);
  FreeArray2D((void **) level->source);
  FreeArray1D((void *)  level->bc_inn);
  if (level->prev_defect != NULL){
    FreeArray2D((void **) level->prev_defect);
  }
  if (level->curr_error != NULL){
    FreeArray2D((void **) level->curr_error);
  }
  free(level);
}

/* *************************************************************** */
int CalculateMaxIter(MGGrid *grid, double d)
/*!
 ***************************************************************** */
{
  int nx = grid->np_int_glob[IDIR];
  int ny = grid->np_int_glob[JDIR];
  int nz = grid->np_int_glob[KDIR];

  int J = MAX(MAX(nx,ny),nz);
  int iter_max = (int) (4.*d*(double) J);
  return iter_max;
}
