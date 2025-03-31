#ifndef SINK_ACCRETION_RADIUS
  #define SINK_ACCRETION_RADIUS   2.5
#endif
  
#ifndef SINK_CREATE
  #define SINK_CREATE
#endif
  
#ifndef SINK_MERGE_RADIUS
  #define SINK_MERGE_RADIUS       2.5
#endif
  
#ifndef SINK_DENSITY_THRESHOLD
  #define SINK_DENSITY_THRESHOLD   0
#endif

void     SinkCreate(Data *, Grid *);
void     SinkSymmetricMerging(Data *, Grid *, double);
void     SinkMerge(Data *, Grid *);
void     SinkAccrete(Data *, Grid *);
void SinkAccreteNU(Data *d, Grid *grd);
