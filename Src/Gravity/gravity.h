/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Gravity module header file.
  Contains basic macros definitions, functions declarations used by gravity module.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#define STAT 0
#define ACC  1

#define GRAV_ISOLATED 0
#define GRAV_PERIODIC 1

#define M_JACOBI  0
#define M_GS      1
#define M_SOR     2
#define M_RKL     3
#define MULTIGRID 4

#define MG_JACOBI 0
#define MG_GS     1
#define MG_SOR    2
#define MG_RKL    3

#ifndef SOLVE_AT_SUBSTEPS
  #define SOLVE_AT_SUBSTEPS  NO
#endif

#ifndef GRAV_SOLVER
  #define GRAV_SOLVER MULTIGRID
#endif

#ifndef MG_KERNEL
  #define MG_KERNEL MG_RKL
#endif

#ifndef S_TYPE
  #define S_TYPE ACC
#endif

#ifndef MG_SMOOTHER
  #define  MG_SMOOTHER MG_GS
#endif

#ifndef GRAV_BOUNDARY
  #define GRAV_BOUNDARY GRAV_ISOLATED
#endif

#ifndef SHOW_POISSON_NORM
  #define SHOW_POISSON_NORM  NO
#endif

typedef struct MGGrid_
{
  int    np_int_glob[3];
  int    np_tot_glob[3];
  int    np_int[3];
  int    np_tot[3];
  double *x[3];
  double *xl[3];
  double *xr[3];
  double *dx[3];
  double *dxp[3];
  double *dxm[3];
  double dxmin[3];
  double dlmin;
  double ***dV;
  
  int gp;
  int lbeg[3];
  int lend[3];
  int lbound[3];
  int rbound[3];
  int nproc[3];
  int coord[3];
  int uniform;
  
  #ifdef PARALLEL
  int rank;
  int *cord;
  int *l_nbr;
  int *r_nbr;
  MPI_Comm comm;
  MPI_Comm cartcomm;
  #endif
} MGGrid;

typedef struct BoundarStruct_
{
  double **xbound[2];
  double **ybound[2];
  double **zbound[2];
} BoundaryStruct;


typedef struct LEVEL_INFO_
{
  MGGrid *grid;
  double ***sol;
  double ***source;
  double sT;
  double omegaSOR;
  BoundaryStruct boundary;
} LEVEL_INFO;


/* function declaration for gravity_utils.c*/
void   ResetArray(void* arr, int n, size_t dsize);
void   CalculateGravAcceleration(Data *d, Grid *grd);
double CalculateMeanSource(double ***S, MGGrid *grd);
void   UpdateBoundary(double ***u, double ***Y, MGGrid *grid);
MGGrid *MakeSingleGrid(Grid *grd);
void   FillGhostSingleGrid(double ***u, MGGrid *grid);

/* functions declaration for singlegrid.c */

void   SingleGridSolver(double ***S, double ***pot, Grid *grd, MGGrid *grid, double);



/* function declation for poisson_solvers.c*/
void   UpdatePeriodicBoundary(double ***u, int par_dim[], MGGrid *grd);
double Jacobi3D(double ***u, double ***S, double sT, MGGrid *grd);
double GaussSeidel3D(double ***u, double ***S, double sT, MGGrid *grd);
double SOR3D(double ***u, double ***S, double sT, MGGrid *grd, double *omega);
void   caLRHS3D(double ***u, double ***S, double sT, double ***rhs, MGGrid *grd);
double RKL3D(double ***u, double ***Y_m1, double ***Y_m2, double ***MY_0, double ***MY_m1, double ***S, double sT, int s_RKL, MGGrid *grd);

/* function declaration for multipole.c*/

void   UpdateMultipoleBoundary(double ***u,double ***rho, MGGrid *grid);
void   CalculateCOM(double ***rho, MGGrid *grd, double *x1cm, double *x2cm, double *x3cm);
void   CalculateMoments(double ***rho, MGGrid *grd, int lmax, double x1cm, double x2cm, double x3cm, double *Qlm_C, double *Qlm_S);
long long factorial(int n);
long long double_factorial(int n);
double calLegPolyL(int l, double x);
double P_mm(int m, double x);
double calassocLegPolyLM(int l, int m, double, double, double x);
void   update_x3(double ***, MGGrid *, int, double, double, double, double *, double *);
void   update_x2(double ***, MGGrid *, int, double, double, double, double *, double *);
void   update_x1(double ***, MGGrid *, int, double, double, double, double *, double *);


/* function declaration for rklUtils.c */
void   maximum(double [], double [], double *, int);
int    argmin(int *, int);
double Pl(int, double);
double eigen_value3D(int, int, int, int, int, int, double, double, double);
int    s_optimal_k3D(int, int, int, int, int, int, double, double, double);
int    s_optimal3D(int, int, int, double, double, double, double);
int    *s_array3D(int, int, int, double, double, double);


/* function declaration for mpi_utils.c*/

#ifdef PARALLEL
  MPI_Datatype x_exchange(int lenx, int leny, int lenz);
  MPI_Datatype x_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);
  MPI_Datatype y_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);
  MPI_Datatype z_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);
  void         BoundaryExchange3D(MGGrid *, int *, int *, MPI_Datatype, char *, MPI_Comm);
#endif

/* function declaration for mg_utils.c */
void       InitializeGravitySolver(Grid *);
int        FindMaximumLevelNumber(Grid *);
MGGrid     *MakeMGGrids(Grid *, int);
LEVEL_INFO *SetLevelInfo(MGGrid *, int);

void   FreeLevelInfo(LEVEL_INFO );
int    CalculateMaxIter(MGGrid *, double);
double Calculate_sT(double ***, MGGrid *);
double CalculateOmegaSOR(MGGrid *grid);
void   FillGhost(double ***, MGGrid *);
void   Restriction(double ***, double ***, MGGrid *, MGGrid *);
void   Prolongation(double ***, double ***, MGGrid *, MGGrid *);
void   CalculateResidual(double ***, double ***, double, double ***, MGGrid *, double);
void   CorrectSolution(double ***, double ***, MGGrid *);

/* function declaration for mg_utils_nu.c */
void FillGhostNU(double ***u, MGGrid *grid);
void RestrictionNU(double ***uc, double ***uf, MGGrid *gridc, MGGrid *gridf);
void ProlongationNU(double ***uf, double ***uc, MGGrid *gridf, MGGrid *gridc);
void CalculateResidualNU(double ***u, double ***S, double sT, double ***defect, MGGrid *grid, double src_coeff);
void BoundaryReconstructNU(double ***u, BoundaryStruct boundary, MGGrid *grid);

/* function declaration for mutigrid.c */
void MultigridSolver(double ***, double ***, Grid *, LEVEL_INFO *, int, double);

/* function declaration for multigrid_nu.c */
void MultigridSolverNU(double ***S, double ***phi, Grid *grd, LEVEL_INFO *levels, int n_mglevels, double tol);

/* functions declaration in mg_boundary.c*/
void   DefineBoundary(double ***rho, MGGrid *grd, BoundaryStruct boundary);
void   BoundaryReconstruct(double ***u, BoundaryStruct boundary, MGGrid *grid);


/* function declaration for mg_solvers.c */
double MG_JacobiSolver(double ***, double ***, double, MGGrid *, BoundaryStruct, double);
double MG_GaussSeidelSolver(double ***, double ***, double, MGGrid *, BoundaryStruct, double);
double MG_SORSolver(double ***, double ***, double, MGGrid *, BoundaryStruct, double);
void   CalculateRHS(double ***, double ***, double, double ***, MGGrid *, double);
void   CopyBoundary(double ***, double ***, MGGrid *);
double MG_RKLSolver(double ***, double ***, double , int, MGGrid *, BoundaryStruct, double);

/* function declaration for mg_solvers_nu.c */
double MG_GaussSeidelSolverNU(double ***, double ***, double, MGGrid *, BoundaryStruct, double);
double MG_SORSolverNU(double ***, double ***, double, MGGrid *, BoundaryStruct, double, double);


#define ResetArray1D(arr, nx, type)         ResetArray((void *) arr, nx, sizeof(type))
#define ResetArray2D(arr, nx, ny, type)     ResetArray((void *) arr[0], nx*ny, sizeof(type))
#define ResetArray3D(arr, nx, ny, nz, type) ResetArray((void *) arr[0][0], nx*ny*nz, sizeof(type));


