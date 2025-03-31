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
#define  EOS                            POLYTROPIC
#define  ENTROPY_SWITCH                 NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  ROTATING_FRAME                 NO

/* -- Self-Gravity Options -- */

#define  GRAV_SOLVER                    MULTIGRID
#define  GRAV_BOUNDARY                  GRAV_ISOLATED
#define  MG_SMOOTHER                    MG_SOR
#define  MG_KERNEL                      MG_SOR

/* -- user-defined parameters (labels) -- */


/* [Beg] user-defined constants (do not change this line) */

#define  UNIT_DENSITY                   (1e-8)
#define  UNIT_LENGTH                    (2.93e8)
#define  UNIT_VELOCITY                  (1e5)
#define  LIMITER                        MC_LIM
#define  POISSON_EPS                    1e-7

/* [End] user-defined constants (do not change this line) */
