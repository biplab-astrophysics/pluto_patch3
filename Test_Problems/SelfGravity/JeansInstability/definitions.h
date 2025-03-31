#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 PARABOLIC
#define  TIME_STEPPING                  RK3
#define  NTRACER                        0
#define  SELF_GRAV                      YES
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            1

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            ISOTHERMAL
#define  ENTROPY_SWITCH                 NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  ROTATING_FRAME                 NO

/* -- Self-Gravity Options -- */

#define  GRAV_SOLVER                    MULTIGRID
#define  GRAV_BOUNDARY                  GRAV_PERIODIC

/* -- user-defined parameters (labels) -- */

#define  CS                             0

/* [Beg] user-defined constants (do not change this line) */

#define  POISSON_EPS                    1.0e-7
#define  UNIT_LENGTH                    1
#define  UNIT_VELOCITY                  1
#define  UNIT_DENSITY                   1
#define  REDUCED_G                      1
#define  LIMITER                        MC_LIM

/* [End] user-defined constants (do not change this line) */
