/* ///////////////////////////////////////////////////////////////////// */
/*!
 \ file                                                                    *
 \brief Clump identification and sink (star cluster) formation module.

 This module implements the identification of star-forming clumps in a
 gas density field and the subsequent creation and evolution of sink
 particles representing star clusters.

 The workflow is based on:
 1. Identification of connected overdense structures using a
 FellWalker-style algorithm (ClumpFind).
 2. Extraction of local and global density maxima within each clump.
 3. Evaluation of physical conditions for star formation, including
 turbulence-regulated star formation efficiency.
 4. Conversion of gas mass into stellar mass via sink particle growth.

 Clumps are intended to represent giant molecular clouds (GMCs), while
 sink particles represent embedded star clusters rather than individual
 collapsing objects.

 Key physical assumptions:
 - Star formation is restricted to cold gas (T < 10^4 K).
 - The density PDF is approximated as log-normal.
 - Star formation follows a turbulence-regulated SFR model.
 - Sink radius controls clustering scale, not individual collapse.

 \author A. Mandal (amandal@aip.de)
 \date   March 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include <limits.h>

#ifndef phi_x
  #define phi_x       0.19
#endif

#ifndef phi_t
  #define phi_t       2.04
#endif

#ifndef epsilon_SFR
  #define epsilon_SFR 0.015
#endif

#ifndef b_turb
  #define b_turb      0.5
#endif

#define APPEND(a,b,n,type) {\
  a = realloc(a,(n+1)*sizeof(type));\
  a[n] = b;\
  }

#ifndef CLUMP_DENS_THRESH
  #define CLUMP_DENS_THRESH  100
#endif

#ifndef CLUMP_JUMP
  #define CLUMP_JUMP 3
#endif

#ifndef CLUSTER_DENS_THRESH
  #define CLUSTER_DENS_THRESH 500
#endif

#ifndef R_SINK
  #define R_SINK 6
#endif

#ifndef R_MERGE
  #define  R_MERGE  R_SINK
#endif

#ifndef CLUMP_MINIMUM_DENS_THRESH
  #define CLUMP_MINIMUM_DENS_THRESH   CLUMP_DENS_THRESH
#endif

#ifndef CLUMP_MIN_CELL
  #define CLUMP_MIN_CELL  ((4)*(4)*(4))
#endif

#ifndef SFR_TEMP_THRESH
  #define SFR_TEMP_THRESH  (1e4)
#endif


/* For hash_table.c file */
//////////////////////////////////////////////////////////////////////
typedef struct{
  int key;
  int value;
}KeyValuePair;

typedef struct{
  KeyValuePair *table;
  int table_size;
  int key_min;
  int key_max;
}HashTable;

uint32_t jenkins_hash(uint32_t);
int      HashFunction(int, int);
void     InitializeHashTable(HashTable *, int);
void     HashInsert(HashTable *, int, int);
int      HashSearch(HashTable *, int);
void     FreeHashTable(HashTable *);
////////////////////////////////////////////////////////////////////

/* For kd_tree.c file */
///////////////////////////////////////////////////////////////////
typedef struct kd_node{
  double point[3];
  int index;
  struct kd_node *left, *right;
}kd_node;

kd_node* CreateNode(double [], int);
void     KDInsert(kd_node** , double [], int, int);
void     NearestNeighbor(kd_node*, double [], kd_node**, double*, int);
void     FreeKDTree(kd_node*);
//////////////////////////////////////////////////////////////////

/* For clumps_utils.c */
//////////////////////////////////////////////////////////////////
typedef struct{
  int    id;
  int    acc;
  int    ncell;
  int    ncell_glob;
  int    *icell;
  int    *jcell;
  int    *kcell;
  int    nlocmax;
  int    *ilocmax;
  int    *jlocmax;
  int    *klocmax;
  double *val_locmax;
  int    iglobmax;
  int    jglobmax;
  int    kglobmax;
  double val_globmax;
  double mean_dens;
  double sigmav;
  double alpha;
  double Mach;
  double SFR;
  
  int    nsink;
  uint32_t  *sink_id;
  
  int    n_neib;
  int    *acc_neib;
  double *saddle_neib;
  int    shared;
}Clump;

#define INIT_CLUMP(X) Clump X = {.icell = NULL,\
                                 .jcell = NULL,\
                                 .kcell = NULL,\
                                 .ilocmax = NULL,\
                                 .jlocmax = NULL,\
                                 .klocmax = NULL,\
                                 .val_locmax = NULL,\
                                 .sink_id = NULL,\
                                 .acc_neib = NULL,\
                                 .saddle_neib = NULL}

typedef struct{
  int i;
  int j;
  int k;
  
  double grad;
}Cell;

typedef struct{
  int nclump;
  int ***acc;
  Clump *clumps;
}ClumpFindOutput;

typedef struct{
  int nbound;
  int *acc_bound;
  int isboundary;
  int *n_per_bound;
}ClumpBoundary;

typedef struct{
  int acc;
  int n_neib;
  int *acc_neib;
}MergeStruct;

typedef struct{
  int id;
  int nmember;
  int *acc;
}GroupInfo;

typedef struct{
  int ngroup;
  GroupInfo *groups;
}GroupOutput;

typedef struct{
  int nclump;
  Clump *clumps;
}MergeOutput;

typedef struct{
  double value;
  int index;
}Element;

int             compareElements(const void *, const void *);
int             *argsort(double *, int);
int             compare(const void *, const void *);
void            FreeClumpsData(Clump *, int);
void            FreeClumpInfo(Clump *);
Cell            GradientCheck(double ***, Grid *, int, int, int);
Cell            LargeSearch(double ***, Grid *, int, int, int, int);
int             CheckIsolated(int ***, int, int, int);
ClumpFindOutput ClumpFind(double ***, double, int, Grid *);
int             In(int, int *, int);
ClumpBoundary   CheckBoundary(int ***, int, int, int);
void            FindNeighbors(Clump *, int, int ***, double ***, Grid *);
MergeStruct     *FindClumpsToMerge(Clump *, int, Grid *);
void            DFS(int , MergeStruct *, int *, GroupInfo *, HashTable *, Grid *);
GroupOutput     GroupNeighbors(MergeStruct *, int, Grid *);
Clump           *MergeClumpGroups(Clump *, int *, GroupInfo *, int, double ***, Grid *);
void            FreeGroups(GroupInfo *, int);
void            AssignACC(Clump *, int, int ***, Grid *);
void            CopyClumpInfo(Clump *, const Clump *);
void            ReorderClumps(Data *, Clump *, int);
void            CalculateSFRClump(Data *, Clump *, int, Grid *);
void            CalculateSFR(Data *, Clump *, int, Grid *);

#ifdef PARALLEL

#define  MAX_NEIB  100
typedef struct{
  int    acc;
  int    n_neib;
  int    acc_neib[MAX_NEIB];
}MergeType;

MPI_Datatype ClumpDatatype();

void  RedefineACC(Clump *, int, int ***, Grid *);
int   InStruct(int, MergeType *, int);
Clump *MergeSharedClumps(Clump *, int *, int ***, double ***, Grid *);
int   *GatherSharedClumpsID(Clump *, int, int *, Grid *);


#endif

/* For cluster_utils.c */
//////////////////////////////////////////////////////////////////
typedef struct{
  uint32_t  id;
  int  clump_id;
  double  val_index;
  int ncell;
  int *icell;
  int *jcell;
  int *kcell;
  
  double val;
  double mass;
  double tage;
  
  int    cell[3];
  double coord[3];
  double speed[3];
  double angmom[3];
  double coord_old[3];
  double speed_old[3];
} Sink;

#define INIT_SINK(Y) Sink Y = {.icell = NULL,\
                               .jcell = NULL,\
                               .kcell = NULL}


void  FreeSinkData(Sink *, int);
void  SinkAssociateClump(Sink *, int, Clump *, int, Grid *);
Sink  *CreateSink(Data *, Clump *, int , Sink *, int *, Grid *, int);
void  SinkAssociateCell(Clump *, int, Sink *, int, Grid *);
void  SinkAddGas(Data *, Sink *, int, Grid *);
void  FreeParticleList(Data *);
void  SinkMergeAfterCreation(Data *, Grid *, int);
void  SinkMerge(Data *, Grid *, int);


/////////////////////////////////////////////////////////////////


void ClusterCreateAddGas(Data *, Grid *);

