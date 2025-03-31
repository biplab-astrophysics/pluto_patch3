#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 PARABOLIC
#define  TIME_STEPPING                  RK3
#define  NTRACER                        0
#define  PARTICLES                      NO
#define  SELF_GRAV                      YES
#define  SOLVE_POISSON                  NO
#define  USER_DEF_PARAMETERS            0

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  INCLUDE_LES                    NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  RADIATION                      NO
#define  ROTATING_FRAME                 NO

/* -- Self-Gravity Options -- */

#define  GRAV_SOLVER                    MULTIGRID
#define  GRAV_BOUNDARY                  GRAV_ISOLATED
#define  MG_SMOOTHER                    MG_SOR
#define  MG_KERNEL                      MG_SOR

/* -- user-defined parameters (labels) -- */


/* [Beg] user-defined constants (do not change this line) */

#define  POISSON_EPS                    1.e-6
#define  UNIT_LENGTH                    1
#define  UNIT_VELOCITY                  1
#define  UNIT_DENSITY                   1
#define  REDUCED_G                      1
#define  LIMITER                        MC_LIM
#define  SHOCK_FLATTENING               MULTID
#define  INITIAL_SMOOTHING              YES

/* [End] user-defined constants (do not change this line) */
