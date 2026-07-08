struct MGGrid_;
typedef struct MGGrid_ MGGrid;

struct MGLevel_;
typedef struct MGLevel_ MGLevel;

struct BStruct_;
typedef struct BStruct_ BStruct;

struct MGData_;
typedef struct MGData_ MGData;


/* function declaration for acceleration_cart.c*/
void CalculateGravAccelerationCart(Data *, MGGrid *);

/* function declaration for restart_grav_cart.c*/
void RestartGravityCart(Data *, Grid *);

/* function declaration for mg_utils.c */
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
void BoundaryReconstructNU(double ***u, BStruct boundary, MGGrid *grid);

/* function declaration for mutigrid.c */
void MultigridSolver(double ***, double ***, MGData *, double);

/* function declaration for multigrid_nu.c */
void MultigridSolverNU(double ***S, double ***phi, MGData *, double tol);

/* functions declaration in mg_boundary.c*/
void   DefineBoundary(double ***rho, MGGrid *grd, BStruct boundary);
void   BoundaryReconstruct(double ***u, BStruct boundary, MGGrid *grid);


/* function declaration for mg_solvers.c */
double MG_JacobiSolver(double ***, double ***, double, MGGrid *, BStruct, double);
double MG_GaussSeidelSolver(double ***, double ***, double, MGGrid *, BStruct, double);
double MG_SORSolver(double ***, double ***, double, MGGrid *, BStruct, double);
void   CalculateRHS(double ***, double ***, double, double ***, MGGrid *, double);
void   CopyBoundary(double ***, double ***, MGGrid *);
double MG_RKLSolver(double ***, double ***, double , int, MGGrid *, BStruct, double);

/* function declaration for mg_solvers_nu.c */
double MG_GaussSeidelSolverNU(double ***, double ***, double, MGGrid *, BStruct, double);
double MG_SORSolverNU(double ***, double ***, double, MGGrid *, BStruct, double, double);
