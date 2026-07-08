/* ////////////////////////////////////////////// */
/*!
  \file
  \brief Gravity module header file.
  Contains basic macros definitions, functions declarations used by gravity module.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#if GEOMETRY == CARTESIAN
  #include "Gravity/Cartesian/gravity_cartesian.h"
#elif GEOMETRY == SPHERICAL
  #include "Gravity/Spherical/gravity_spherical.h"
#elif GEOMETRY == POLAR
  #include "Gravity/Polar/gravity_polar.h"
#else
  #error Self-gravity does not works in the selected geometry.
#endif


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

#define  GS_POINT 0
#define  GS_LINE  1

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

#ifndef NPAD_JAMES
  #define  NPAD_JAMES  16
#endif

#ifndef POISSON_EPS
  #define POISSON_EPS  1e-8
#endif

#ifndef MODE_FILTERING
  #define MODE_FILTERING  NO
#endif

#ifndef MODE_FILTERING_TOL
  #define MODE_FILTERING_TOL POISSON_EPS
#endif

#define MAX_MG_LEVELS 500

#define MPI_REQ_COUNT_2D  8
#define MPI_REQ_COUNT_3D  12

#define MAX_ITR_TAG 1000
#define MAX_ITER_LINE 16

extern int g_curr_mg_level;
#if GEOMETRY != CARTESIAN
extern int g_mode;
#endif

#ifdef PARALLEL
typedef struct Xchg_{
  MPI_Datatype type_lr[3];
  MPI_Datatype type_rl[3];

  int tag1[3];
  int tag2[3];

  int sendb1[3];
  int sendb2[3];
  int recvb1[3];
  int recvb2[3];

}Xchg;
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

  double dxbeg_root[3];
  double dxend_root[3];
  double xcbeg_root[3];
  double xcend_root[3];
  
  double min_aspect;
  double max_aspect;

  double ***dV;

  double *x_glob[3];
  double *xl_glob[3];
  double *xr_glob[3];
  double *dx_glob[3];
  
  int gp;
  int ngh[3];
  int level;

  int gbeg[3];        /**< Global start index for the global array. */
  int gend[3];        /**< Global end   index for the global array. */
  int beg[3];         /**< Global start index for the local array. */
  int end[3];         /**< Global end   index for the local array. */
  int lbeg[3];        /**< Local start  index for the local array. */
  int lend[3];        /**< Local end    index for the local array. */

  int lbound[3];
  int rbound[3];

  int nproc[3];
  int coord[3];
  int uniform;
  int full_domain;    /**< Only valid for spherical coodinate> */

#if GEOMETRY == SPHERICAL
  double *Ri;
  double *Sj;
  double *rp_fac;
  double *rm_fac;
  double *tp_fac;
  double *tm_fac;

  double *a1;
  double *c1;
  double ***b1;

  double **a2;
  double **c2;
  double ***b2;
#endif

#if GEOMETRY == POLAR
  double *Ri;
  double *rp_fac;
  double *rm_fac;
  double *zp_fac;
  double *zm_fac;

  double *a1, *a2;
  double *c1, *c2;
  double ***b1, ***b2;
#endif

  int type[3];

#if GEOMETRY != CARTESIAN
  fftw_plan fft_plan;
  fftw_plan ifft_plan;

  dblcmplx *in;
  dblcmplx *out;
  dblcmplx ***phi_fft_zero;
  dblcmplx ***phi_fft_full;
  dblcmplx ***rho_fft;
  double *val_max[2];

  int  nactive;
  int *active_modes;
  int *active;


  double **omegaSOR_x1;
  double **omegaSOR_x2;
  double *omegaSOR_glob;
#endif
  
#ifdef PARALLEL
  int rank;
  int row_rank;
  int col_rank;
  int row_nproc;
  int col_nproc;
  int *cord;
  int *l_nbr;
  int *r_nbr;
  MPI_Comm comm;
  MPI_Comm cartcomm;
  MPI_Comm row_comm;
  MPI_Comm col_comm;
  int rneib_row;
  int lneib_row;
  int rneib_col;
  int lneib_col;

  // structures for boundary exchange for DOUBLE, INT, COMPLEX datatype
  Xchg double_estruct2d;
  Xchg double_estruct3d;
  
  Xchg int_estruct2d;
  Xchg int_estruct3d;
  #if GEOMETRY != CARTESIAN
  Xchg complex_estruct2d;
  Xchg complex_estruct3d;
  #endif

#endif
} MGGrid;

typedef struct BStruct_
{
  double **xbound[2];
  double **ybound[2];
  double **zbound[2];
} BStruct;


typedef struct MGLevel_
{
  MGGrid *grid;
  #if GEOMETRY == CARTESIAN
  double ***sol;
  double ***source;
  double ***prev_defect;
  double ***curr_error;
  #else
  dblcmplx ***sol;
  dblcmplx ***source;
  dblcmplx ***prev_defect;
  dblcmplx ***curr_error;
  #endif

  double sT;
  double omegaSOR;
  BStruct boundary;
} MGLevel;

typedef struct MGLevelReal_
{
  MGGrid *grid;
  #if GEOMETRY == CARTESIAN
  double ***sol;
  double ***source;
  double ***prev_defect;
  double ***curr_error;
  #else
  double ***sol;
  double ***source;
  double ***prev_defect;
  double ***curr_error;
  #endif

  double **bc_inn;

  double sT;
  double omegaSOR;
  BStruct boundary;
} MGLevelReal;

typedef struct GreensFunction_{
  double ***LtoL;
  double ***LtoT;
  double ***LtoR;
  double ***LtoB;

  double ***TtoL;
  double ***TtoT;
  double ***TtoR;
  double ***TtoB;

  double ***RtoL;
  double ***RtoT;
  double ***RtoR;
  double ***RtoB;

  double ***BtoL;
  double ***BtoT;
  double ***BtoR;
  double ***BtoB;

}GreensFunction;

typedef struct MGData_
{
  int      mg_nlevel;
  MGLevel *mg_levels[MAX_MG_LEVELS];
  MGGrid  *mg_grids[MAX_MG_LEVELS];
  MGGrid  *base_grid;
}MGData;

typedef struct GravBC_{
  GreensFunction *gf;
  #if GEOMETRY != CARTESIAN
  Charge *surf_charge;
  #endif
}GravBC;


/* function declaration for gravity_utils.c*/
void   InitializeGravitySolver(Data *d, Grid *grid, cmdLine *);
void   FinalizeGravitySolver(Data *d);
void   RestartGravity(Data *d, Grid *grid);
double CalculateOmegaSOR(MGGrid *);
double CalculateMeanSource(double ***, MGGrid *);

/* function declaration for acceleration.c */
void   CalculateGravAcceleration(Data *, MGGrid *);

/* function declaration for sg_boundary.c */
void   UpdateBoundary(double ***, double ***, MGGrid *);
void   FillGhostSingleGrid(double ***, MGGrid *);

/* function declaration for mg_grid.c */
void MakeSingleGrid(MGGrid *, Grid *);
void MakeMGGrids(MGGrid **, int , Grid *);
void MakeSingleGridPolar(MGGrid *, Grid *);
void MakeMGGridsPolar(MGGrid **, int , Grid *);
void FreeMGGrid(MGGrid *);
double ComputeLogSym_t(double, double, double, double);
double ComputeLogSym_y(double, double, double, double);

/* functions declaration for singlegrid.c */

void   SingleGridSolver(double ***, double ***, Grid *, MGGrid *, double);


/* function declation for poisson_solvers.c*/
void   UpdatePeriodicBoundary(double ***, int [], MGGrid *);
double Jacobi3D(double ***, double ***, double, MGGrid *);
double GaussSeidel3D(double ***, double ***, double, MGGrid *);
double SOR3D(double ***, double ***, double, MGGrid *, double *);
void   caLRHS3D(double ***, double ***, double, double ***, MGGrid *);
double RKL3D(double ***, double ***, double ***, double ***, double ***, double ***, double, int, MGGrid *);

/* function declaration for lp.c */
long long factorial(int);
long long double_factorial(int);
double    calLegPolyL(int, double);
double    P_mm(int, double);
double    calassocLegPolyLM(int, int, double, double, double);


/* function declaration for multipole.c*/

void   UpdateMultipoleBoundary(double ***, double ***, MGGrid *);
void   CalculateCOM(double ***, MGGrid *, double *, double *, double *);
void   CalculateMoments(double ***, MGGrid *, int, double, double, double, double *, double *);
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
void InitXchg(MGGrid *grid, Xchg *itype, MPI_Datatype datatype, int ndim);
void CreateSwappedCommunicator(int *dims, int *periods,
                               MPI_Comm old_comm, MPI_Comm *new_comm);
  MPI_Datatype x_exchange(int lenx, int leny, int lenz);
  MPI_Datatype x_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);
  MPI_Datatype y_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);
  MPI_Datatype z_exchange_3D(int, int, int, int, int, int, int, int, MPI_Datatype);

  void BExchange3D(char *, MPI_Datatype, MGGrid *);
  void BExchange2D(char *, MPI_Datatype, MGGrid *);
  void CoordinateExchange(MGGrid *, double **);
  void BExchange3DNB(char *, MPI_Datatype, MGGrid *,
                     MPI_Request *, int);
  void BExchange2DNB(char *, MPI_Datatype, MGGrid *,
                     MPI_Request *, int);
#endif

/* function declaration for mg_utils_common.c */
int  IsPowerOfTwo(int);
void CheckMultigridConfiguration(Grid *);
int  FindMaximumLevelNumber(Grid *);
void InitMGLevels(MGLevel **, MGGrid **, int);
void InitMGLevelsReal(MGLevelReal **, MGGrid **, int);
void FreeMGLevel(MGLevel *);
void FreeMGLevelReal(MGLevelReal *);
int  CalculateMaxIter(MGGrid *, double);

/* function declaration for solve_poisson.c */
void SolvePoisson(Data *d, double ***, double ***, Grid *);

void SaveDGFLeftToAll(MGGrid *, GreensFunction *gf);
void SaveDGFRightToAll(MGGrid *, GreensFunction *gf);
void SaveDGFTopToAll(MGGrid *, GreensFunction *gf);
void SaveDGFBottomToAll(MGGrid *, GreensFunction *gf);
void SaveDGF(MGGrid *, GreensFunction *gf);

void ReadDGFLeftToAll(MGGrid *, GreensFunction *gf);
void ReadDGFRightToAll(MGGrid *, GreensFunction *gf);
void ReadDGFTopToAll(MGGrid *, GreensFunction *gf);
void ReadDGFBottomToAll(MGGrid *, GreensFunction *gf);
void ReadDGF(MGGrid *, GreensFunction *gf);

#if GEOMETRY != CARTESIAN
void InitSurfaceCharge(MGGrid *grid, Charge *surf_charge);
void FreeSurfaceCharge(MGGrid *grid, Charge *surf_charge);
void CalculateSurfaceCharge(dblcmplx ***u, MGGrid *grid, Charge *surf_charge);
void CalculateBoundaryPotentialJames(dblcmplx ***u, MGGrid *grid,
                                     GreensFunction *gf, Charge *surf_charge);


void ThomasSerial(double *a, double *b, double *c, dblcmplx *d,
                  dblcmplx *x, int n);
void CyclicReductionSerial(double *a, double *b, double *c,
                           dblcmplx *F, dblcmplx *x, int n,
                           int gbeg, int gend);

void ThomasSerialReal(double *a, double *b, double *c, double *d,
                      double *x, int n);
void CyclicReductionSerialReal(double *a, double *b, double *c,
                               double *F, double *x, int n,
                               int gbeg, int gend);
#ifdef PARALLEL
void HaloExchange(char *buf, MPI_Datatype dtype, int beg, int end,
                  int rank, int nproc, MPI_Comm comm);
void PCRBackward(double *aa[], double *bb[], double *cc[],
                 dblcmplx *FF[], dblcmplx *xx[], int level,
                 int begs[], int ends[], int rank, int nproc, MPI_Comm comm);
void PCRForward(double *aa[], double *bb[], double *cc[],
                dblcmplx *FF[], int level, int begs[], int ends[],
                int rank, int nprocs, MPI_Comm comm);
void PCRThomasSolver(double *a, double *b, double *c,
                     dblcmplx *F, dblcmplx *x, int n,
                     int beg, int end, int rank, int nprocs, MPI_Comm comm);

void PCRBackwardReal(double *aa[], double *bb[], double *cc[],
                     double *FF[], double *xx[], int level,
                     int begs[], int ends[], int rank, int nproc, MPI_Comm comm);
void PCRForwardReal(double *aa[], double *bb[], double *cc[],
                    double *FF[], int level, int begs[], int ends[],
                    int rank, int nprocs, MPI_Comm comm);
void PCRThomasSolverReal(double *a, double *b, double *c,
                         double *F, double *x, int n,
                         int beg, int end, int rank, int nprocs, MPI_Comm comm);
#endif
#endif
