/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \brief  Clump-based sink particle creation and gas accretion routine.
 *
 * This module implements the full pipeline for sink (particle) creation
 * and gas accretion based on clump finding in a hydrodynamic simulation.
 *
 * The workflow is as follows:
 *
 * 1. Convert conserved variables to primitive variables.
 * 2. Identify dense clumps in the gas density field using a threshold
 *    and structural criteria.
 * 3. Build clump connectivity using neighbor search and adjacency rules.
 * 4. Group connected clumps into larger structures.
 * 5. Merge overlapping or connected clump groups (including MPI shared ones).
 * 6. Reorder and finalize clump structures.
 * 7. Compute star formation rates (SFR) for each clump.
 * 8. Initialize sink particles from previously existing particles.
 * 9. Associate sinks with clumps and grid cells.
 * 10. Create new sink particles from eligible clumps.
 * 11. Accrete gas onto sink particles and update their properties.
 * 12. Insert newly created sinks into the global particle list.
 * 13. Perform post-processing merges to remove duplicate/nearby sinks.
 * 14. Enforce boundary consistency and exchange particle data in MPI runs.
 *
 * The algorithm ensures:
 * - Conservation of mass, momentum, and angular momentum during accretion.
 * - Consistent sink creation across MPI domains.
 * - Removal of numerical artifacts from domain decomposition.
 *
 * Parallelization:
 * - MPI-based exchange of clump connectivity and sink data.
 * - Synchronization barriers ensure consistency after sink updates.
 *
 * \author A. Mandal
 * \date   Maech 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
void ClusterCreateAddGas(Data *d, Grid *grid)
/*!
 * Main driver for cluster (sink particle) creation and gas accretion.
 *
 * This function identifies dense clumps in the
 * computational domain, converts them into sink particles, and updates
 * their properties by accreting surrounding gas.
 *
 * The procedure includes:
 *
 * - Density field construction from primitive variables
 * - Clump detection using threshold-based segmentation
 * - Neighbor identification and clump grouping
 * - Optional MPI-aware merging of shared clumps
 * - Star formation rate estimation per clump
 * - Initialization of sink particles from existing particle set
 * - Association of sinks with clumps and grid cells
 * - Creation of new sinks from eligible clumps
 * - Gas accretion onto sinks (mass, momentum, angular momentum)
 * - Updating existing particles and inserting newly created ones
 * - Post-processing sink merging to avoid duplicates
 * - Boundary enforcement and MPI exchange of particle data
 *
 * Memory management:
 * - Dynamically allocated clump and density arrays are freed at exit.
 * - Temporary sink arrays are allocated, expanded, and released safely.
 *
 * Parallel considerations:
 * - MPI synchronization ensures consistent clump/sink states.
 * - Domain decomposition effects are mitigated via post-merge step.
 *
 * \param d     Pointer to PLUTO data structure
 * \param grid  Pointer to PLUTO grid structure
 *********************************************************************** */
{
  int i, j, k, n, dir;
  int nclump;
  int ***acc;
  Clump *clumps;
  RBox box;

  static double ***dens = NULL;
  if (dens == NULL){
    dens = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
  }
  DOM_LOOP(k,j,i) dens[k][j][i] = d->Vc[RHO][k][j][i];
  
  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  ConsToPrim3D (d->Uc, d->Vc, d->flag, &box, grid);
  
  ClumpFindOutput clump_info = ClumpFind(dens, CLUMP_DENS_THRESH, CLUMP_JUMP, grid);
  
  clumps  = clump_info.clumps;
  nclump  = clump_info.nclump;
  acc     = clump_info.acc;
  
  FindNeighbors(clumps, nclump, acc, dens, grid);
  
  MergeStruct *clumps_to_merge = FindClumpsToMerge(clumps, nclump, grid);


  GroupOutput groups_info = GroupNeighbors(clumps_to_merge, nclump, grid);  
  GroupInfo   *groups = groups_info.groups;
  int         ngroup = groups_info.ngroup;
  
  // Free elements of clumps_to_merge //
  for (i=0; i<nclump; i++){
    free(clumps_to_merge[i].acc_neib);
    clumps_to_merge[i].acc_neib = NULL;
  }
  free(clumps_to_merge);
  clumps_to_merge = NULL;


  clumps = MergeClumpGroups(clumps, &nclump, groups, ngroup, dens, grid);
  
  // Free group info //
  FreeGroups(groups,ngroup);    

  #ifdef PARALLEL
  
    AssignACC(clumps, nclump, acc, grid);
    
    int  par_dim[3] = {0, 0, 0};
    DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
               par_dim[1] = grid->nproc[JDIR] > 1;  ,
               par_dim[2] = grid->nproc[KDIR] > 1;)
             
    AL_Exchange_dim ((char *)acc[0][0], par_dim, SZ_int);
    
    clumps = MergeSharedClumps(clumps,&nclump,acc,dens,grid);
    
  #endif

  ReorderClumps(d, clumps, nclump);
  
  
  //Finally calculate the SFR for the each of the final clumps
  CalculateSFR(d, clumps, nclump, grid);
  
  
  //define sinks array to store and create new particles
  int    nsink = 0; 
  Sink   *sinks = (Sink*)malloc(nsink*sizeof(Sink));
  
  // store the previously created particles to the sinks array
  particleNode  *curNode;
  Particle *p;
  int nsink_old;
  int count;
  
  count = 0;
  PARTICLES_LOOP(curNode,d->PHead){
    p = &(curNode->p);
    
    // initialize a sink structure
    INIT_SINK(sink);
    
    sink.id = p->id;
    memcpy(sink.cell,p->cell,3*sizeof(int));
    memcpy(sink.coord,p->coord,3*sizeof(double));
    memcpy(sink.speed,p->speed,3*sizeof(double));
    memcpy(sink.angmom,p->angmom,3*sizeof(double));

    sink.mass = p->mass;
    sink.val  = d->Vc[RHO][sink.cell[KDIR]][sink.cell[JDIR]][sink.cell[IDIR]];
    sink.clump_id = -1;
    sink.tage = p->tage;
    
    APPEND(sinks,sink,nsink,Sink);
    nsink++;
  }
  
  nsink_old = nsink;
  
  SinkAssociateClump(sinks, nsink, clumps, nclump, grid);
  
  //create new sinks at this time step
  sinks = CreateSink(d, clumps, nclump, sinks, &nsink, grid, R_MERGE);
  
  
  SinkAssociateCell(clumps, nclump, sinks, nsink, grid);
  
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif  
  
  //Add mass, vel, angmom etc to the sinks    
  SinkAddGas(d, sinks, nsink, grid);
  
  //update the existing particle properties
  count=0;
  PARTICLES_LOOP(curNode,d->PHead){
    p = &(curNode->p);
    
    p->mdot = (sinks[count].mass - p->mass)/g_dt;
    p->mass = sinks[count].mass;
    p->tage = sinks[count].tage;
    
    memcpy(p->coord,sinks[count].coord,3*sizeof(double));
    memcpy(p->speed,sinks[count].speed,3*sizeof(double));
    memcpy(p->angmom,sinks[count].angmom,3*sizeof(int));
    
    count++;
    if (count >= nsink_old) break;
  } 
  
  
  // now insert the newly created particles to the linked list
  int status;
  Particle newP;
  
  for (n=nsink_old; n<nsink; n++){
    memcpy(newP.coord,sinks[n].coord,3*sizeof(double));
    memcpy(newP.speed,sinks[n].speed,3*sizeof(double));
    memcpy(newP.angmom,sinks[n].angmom,3*sizeof(double));
    memcpy(newP.cell,sinks[n].cell,3*sizeof(int));
    memcpy(newP.coord_old,sinks[n].coord_old,3*sizeof(double));
    memcpy(newP.speed_old,sinks[n].speed_old,3*sizeof(double));
    
    newP.mass  = sinks[n].mass;
    newP.mdot  = sinks[n].mass/g_dt;
    newP.tinj  = g_time;
    newP.tage  = g_time;
    newP.id    = sinks[n].id;
    newP.color = 0;
    
    status = Particles_Insert(&newP, d, PARTICLES_CREATE_WITH_ID, grid);

    if (!status){
      print("ClusterCreateAddGas(): Particles_Inject(): error\n");
      QUIT_PLUTO(1);
    }
  }
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  // This is necessary to avoid domain decomposition effect
  SinkMergeAfterCreation(d,grid,R_MERGE);
  
  
  // merge sink if necessary
  #if SINK_MERGING == YES
  SinkMerge(d, grid, R_MERGE);
  #endif
  
  //Fix the particle boundary
  Particles_Boundary(d, grid);
  Particles_BoundaryExchange(d, grid);
  
  
  // Free all the allocated data //
  FreeArray3D((void ***) acc);
  FreeClumpsData(clumps, nclump);
  FreeSinkData(sinks,nsink);
  
  MPI_Barrier(MPI_COMM_WORLD);
  
}
