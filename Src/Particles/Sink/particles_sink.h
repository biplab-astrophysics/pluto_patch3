#define  STAR     0
#define  CLUSTER  1


#define PARTICLES_SINK_NCELL_MAX  0.5

#ifndef SINK_SOFTENING_RADIUS
  #define SINK_SOFTENING_RADIUS   4.5
#endif
  
#ifndef PARTICLES_SINK_SUBCYCLE
  #define PARTICLES_SINK_SUBCYCLE YES
#endif
  
#ifndef SINK_SUBCYCLE_FACTOR
  #define SINK_SUBCYCLE_FACTOR    0.01
#endif

#ifndef SOLVE_AFTER_CREATION
  #define  SOLVE_AFTER_CREATION   NO
#endif


#if SINK_BOUNDARY == PERIODIC
extern double ****EwaldField;
extern double dx_ewald;
extern double dy_ewald;
extern double dz_ewald;
#endif

extern double g_sinkFormStartTime;

typedef struct Particle_{
  double coord[3];
  double speed[3];
  double coord_old[3];
  double speed_old[3];
  double coord_cart[3];
  double speed_cart[3];
  double acc[3];
  double acc_ind[3];
  double acc_old[3];
  double angmom[3];
  double angmom_old[3];
  
  double mass;
  double mdot;
  double tinj;
  double tage;
  double color;
  int    cell[3];
  int    gcell[3];
  int    proc;
  uint32_t id;
}Particle;

void     Particles_Set_GlobalIndex(Particle *, Grid *);
Particle *GatherAllParticles(Data *, Grid *);
void     ConvertForceFromCartesian(double, double, double, 
                                   double, double, double, 
                                   double *, double *, double *);
void     ConvertForceToCartesian(double, double, double, 
                                 double, double, double, 
                                 double *, double *, double *);
void     ConvertVelocityToCartesian(double, double, double,
                                    double, double, double,
                                    double *, double *, double *);
void     ConvertVelocityFromCartesian(double, double, double,
                                      double, double, double,
                                      double *, double *, double *);
                                
void     CalculateEwaldField();
void     EwaldCorrection(double, double, double, double *, double *, double *);
void     CorrectForPeriodicBC(double *, double *, double *);

void     CalculateNBodyAcceleration(Data *, Grid *);
void     CalculateCentralAcceleration(Data *, Grid *);
void     CalculateSinkToGasAcceleration(Data *, Grid *);
void     CalculateGasToSinkAcceleration(Data *, Grid *, double ***);
void     SinkAddDirectForces(Data *, Grid *, double ***);
void     AddIndirectGasToSink(Data *, Grid *);
void     AddIndirectSinkToSink(Data *, Grid *);
void     AddIndirectForcesOnSink(Data *, Grid *);

double   SinkGetSubcycleDt(Data *, Grid *);

void     Particles_Sink_Update(Data *, timeStep *, double, Grid *);

void     SinkOutflow(Data *, timeStep *, Grid *);
double   CalculateOutflowDensity(double M_out, double r_out, double theta_out);
double   CalculateMassShape(double rad, double r_out, double theta, double theta_out);
double   AngularSmoothing(double theta, double theta_out);
double   CalculateVelocityShape(double rad, double r_out, double theta, double theta_out);



