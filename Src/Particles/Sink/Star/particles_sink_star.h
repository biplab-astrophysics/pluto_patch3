#ifndef SINK_ACCRETION_RADIUS
  #define SINK_ACCRETION_RADIUS   4.5
#endif
  
#ifndef SINK_CREATE
  #define SINK_CREATE
#endif
  
#ifndef SINK_MERGE_RADIUS
  #define SINK_MERGE_RADIUS  SINK_ACCRETION_RADIUS
#endif
  
#ifndef SINK_DENSITY_THRESHOLD
  #define SINK_DENSITY_THRESHOLD   0
#endif

typedef double (*Function)(double, void *);

void     SinkCreate(Data *, Grid *);
void     SinkSymmetricMerging(Data *, Grid *, double);
void     SinkMerge(Data *, Grid *);
void     SinkAccrete(Data *, Grid *);
void     SinkAccreteNU(Data *d, Grid *grd);

double  CalculateBondiLambda(double);
int     GetGammaIndex(double);
void    CreateBondiProfileTable();
double  NumericalDerivative(Function, void *, double);
int     FindRootNewton(Function, Function, void *, double, double *);
double  BondiEquation(double, void *);
double  CalculateSonicPoint(double);
double *MakePoints(double, double, int);
int     FindAlphaIndex(double);
double  BondiSmallExponent(double);
double  BondiSmallCoefficient(double);
double  BondiSolutionSmall(double, double);
double  BondiSolutionLarge(double);
double  GetBondiAlpha(double, double);
double  CalculateBondiHoyleRadius(double, double, double);
double  CalculateBondiHoyleAccretionRate(double, double, 
                                double, double, double);
extern double **BondiAlphaTab;
extern double  *BondiXTab;
extern int      Ngamma;
extern double   start_xbondi, end_xbondi;


void BondiAccretion(Data *, Grid *);
