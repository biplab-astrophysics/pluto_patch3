#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 PARABOLIC
#define  TIME_STEPPING                  RK3
#define  NTRACER                        0
#define  PARTICLES                      PARTICLES_SINK
#define  SELF_GRAV                      YES
#define  SOLVE_POISSON                  NO
#define  USER_DEF_PARAMETERS            0

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            ISOTHERMAL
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

/* -- Sink Particles Options -- */

#define  ACTIVE_SINK                    YES

/* -- Active Sink Particles Option -- */

#define  SINK_TYPE                      STAR
#define  SINK_CREATE                    YES
#define  SINK_ACCRETION                 YES
#define  NBODY_FORCE                    YES
#define  SINK_BODY_FORCE                NO
#define  SINK_TO_GAS_FORCE              YES
#define  GAS_TO_SINK_FORCE              YES
#define  SINK_OUTFLOW                   NO
#define  SINK_MERGING                   NO
#define  SINK_BOUNDARY                  ISOLATED

 /* -- Sink Creation Options -- */

#define  SINK_CHECK_CONVERGING_FLOW     YES
#define  SINK_CHECK_MIN_POT             YES
#define  SINK_CHECK_JEANS_VIRIAL        YES
#define  SINK_CHECK_NEGATIVE_ENERGY     YES
#define  SINK_SYMMETRIC_MERGE           YES

/* -- user-defined parameters (labels) -- */


/* [Beg] user-defined constants (do not change this line) */

#define  UNIT_LENGTH                    (1.0e17)
#define  UNIT_DENSITY                   (1.26e-18)
#define  UNIT_VELOCITY                  (1.0e5)
#define  LIMITER                        MC_LIM
#define  POISSON_EPS                    1.0e-7
#define  UNIFORM_CARTESIAN_GRID         NO

/* [End] user-defined constants (do not change this line) */
