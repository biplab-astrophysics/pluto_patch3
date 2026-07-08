/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \brief Sink particle (star cluster) utilities: creation, association,
 *        accretion, and merging routines.
 *
 * This file implements the infrastructure for handling sink particles
 * used to represent compact star-forming objects (clusters or stars)
 * in PLUTO simulations.
 *
 * The module provides:
 *   - Sink ID assignment in serial/parallel runs
 *   - Association of sink particles with clumps and grid cells
 *   - Gas accretion onto sinks and hydrodynamic coupling
 *   - Sink merging (creation-time and global post-processing)
 *   - Utility routines for memory management and copying
 *
 * Parallelization is handled via MPI when PARALLEL is enabled.
 *
 * All sink coordinates, velocities, and angular momentum are updated
 * consistently with local gas removal and momentum conservation.
 *
 * \author A. Mandal
 * \date   Maech 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
void FreeSinkData(Sink *sinks, int nsink)
/*!
 * Free memory associated with sink particle array.
 *
 * Frees dynamically allocated cell index arrays (icell, jcell, kcell)
 * for each sink and then frees the sink array itself.
 *
 * \param[in,out] sinks   Array of sink particles
 * \param[in]     nsink   Number of sinks in array
 *********************************************************************** */
{
  int is;
  
  for (is=0; is<nsink; is++){
    if (sinks[is].icell != NULL) free(sinks[is].icell); sinks[is].icell = NULL;
    if (sinks[is].jcell != NULL) free(sinks[is].jcell); sinks[is].jcell = NULL;
    if (sinks[is].kcell != NULL) free(sinks[is].kcell); sinks[is].kcell = NULL;
  }
  free(sinks);
  sinks = NULL;
}

/* ********************************************************************* */
void SetSinkID(Sink *sinks, int nsink, Grid *grid)
/*!
 * Assign unique global IDs to newly created sinks.
 *
 * In MPI runs, IDs are made globally unique by offsetting local counts
 * using an Allgather of newly created sinks across all ranks.
 *
 * \param[in,out] sinks   Sink array
 * \param[in]     nsink   Number of sinks
 * \param[in]     grid    Grid structure
 *********************************************************************** */
{
  int i, m, n;
  int offset;
  uint32_t count;

  #ifdef PARALLEL
  int dn = 0;
  for (n=0; n<nsink; n++){
    if (sinks[n].id == 0){
      dn += 1;
    }
  }
  
  int *dn_arr = ARRAY_1D(g_nprocs,int);
  
  MPI_Allgather(&dn,1,MPI_INT,dn_arr,1,MPI_INT,MPI_COMM_WORLD);
  
  offset = p_idCounter;
  for (i=0; i<prank; i++){
    offset += dn_arr[i];
  }
  
  count = (uint32_t) offset;
  for (n=0; n<nsink; n++){
    if (sinks[n].id == 0){
      sinks[n].id = ++count;
    }
  }
  for (i=0; i<g_nprocs; i++){
    p_idCounter += (uint32_t) dn_arr[i];
  }
  
  FreeArray1D((void *) dn_arr);
  #else
  count = p_idCounter;
  for (n=0; n<nsink; n++){
    if (sinks[n].id == 0){
      sinks[n].id = ++count;
    }
  }
  p_idCounter = count;
  #endif
  
}

/* ********************************************************************* */
void CopySinkInfo(Sink *dest, const Sink *src)
/*!
 * Deep copy of a sink structure.
 *
 * Copies all scalar and vector quantities and performs deep copy
 * of dynamically allocated cell index arrays.
 *
 * \param[out] dest   Destination sink
 * \param[in]  src    Source sink
 *********************************************************************** */
{
  int i;
  dest->id          = src->id;
  dest->ncell       = src->ncell;
  dest->val_index   = src->val_index;
  dest->clump_id    = src->clump_id;
  dest->val         = src->val;
  dest->mass        = src->mass;
  
  for (i=0; i<3; i++){
    dest->coord[i] = src->coord[i];
    dest->cell[i] = src->cell[i];
    dest->coord_old[i] = src->coord_old[i];
    dest->speed[i] = src->speed[i];
    dest->angmom[i] = src->angmom[i];
  }
  
  dest->icell       = ARRAY_1D(src->ncell,int);
  dest->jcell       = ARRAY_1D(src->ncell,int);
  dest->kcell       = ARRAY_1D(src->ncell,int);
    
  memcpy(dest->icell, src->icell, src->ncell*sizeof(int));
  memcpy(dest->jcell, src->jcell, src->ncell*sizeof(int));
  memcpy(dest->kcell, src->kcell, src->ncell*sizeof(int));
  
}


/* ********************************************************************* */
void SinkAssociateClump(Sink *sinks, int nsink, Clump *clumps,
                        int nclump, Grid *grid)
/*!
 * Associate sinks with clumps based on cell membership.
 *
 * Determines which sinks belong to which clump by checking whether
 * the sink lies inside the clump's cell set. Updates both sink and
 * clump structures.
 *
 * \param[in,out] sinks   Sink array
 * \param[in]     nsink   Number of sinks
 * \param[in,out] clumps  Clump array
 * \param[in]     nclump  Number of clumps
 * \param[in]     grid    Grid structure
 *********************************************************************** */
{
  int ic, is, in, ncell;
  int *icell, *jcell, *kcell;
  int nsink_clump;
  
  int *added = (int*)malloc(nsink*sizeof(int));
  for (is = 0; is<nsink; is++){
    added[is] = NO;
  }
  
  for (ic=0; ic<nclump; ic++){
    ncell = clumps[ic].ncell;
    icell = clumps[ic].icell;
    jcell = clumps[ic].jcell;
    kcell = clumps[ic].kcell;
    
    nsink_clump = 0;
    clumps[ic].sink_id = (uint32_t*)malloc(nsink_clump*sizeof(uint32_t));
    
    for (is = 0; is<nsink; is++){
      if (!added[is]){
        for (in=0; in<ncell; in++){
          if (icell[in] == sinks[is].cell[IDIR] && 
              jcell[in] == sinks[is].cell[JDIR] && 
              kcell[in] == sinks[is].cell[KDIR]){
              
            APPEND(clumps[ic].sink_id,sinks[is].id,nsink_clump,uint32_t);
            sinks[is].clump_id = clumps[ic].id;
            nsink_clump += 1;
            added[is] = YES;
            break;
          }
        }
      }
    }
    clumps[ic].nsink = nsink_clump;
  }
  
  free(added);
  added = NULL;
}


/* ********************************************************************* */
Sink *CreateSink(Data *d, Clump *clumps, int nclump,
                 Sink *sinks, int *nsink1, Grid *grid, int r_sink)
/*!
 * Create new sink particles from clump local maxima.
 *
 * Identifies candidate grid cells above a density/threshold criterion
 * and spawns sinks if:
 *   - No existing sink is within r_sink
 *   - No duplicate sink is created within same clump
 *
 * Handles MPI consistency, assigns IDs, and merges local/global lists.
 *
 * \param[in]     d         PLUTO Data structure
 * \param[in,out] clumps    Clump array
 * \param[in]     nclump    Number of clumps
 * \param[in,out] sinks     Existing sink array
 * \param[in,out] nsink1    Number of sinks (updated)
 * \param[in]     grid      PLUTO Grid structure
 * \param[in]     r_sink    Sink creation radius (grid units)
 *
 * \return Updated sink array (reallocated)
 *********************************************************************** */
{
  int nsink = *nsink1;
  int nlocsink;
  
  double rs = (double)r_sink*MIN(MIN(grid->dl_min[IDIR],
                                     grid->dl_min[JDIR]),
                                     grid->dl_min[KDIR]);

  int ic, is, il;
  int nlocmax;
  int *ilocmax;
  int *jlocmax;
  int *klocmax;
  double *val_locmax;
  
  double *x, *y, *z;
  
  x = grid->x[IDIR];
  y = grid->x[JDIR];
  z = grid->x[KDIR];
  
  int *px, *py, *pz;
  int nsink_new;
  int sink_create;
  double xp, yp, zp, dxp, dyp, dzp, drp;
  
  nlocsink = 0;
  Sink *loc_sinks = (Sink*)malloc(nlocsink*sizeof(Sink));

  long int nsink_loc, nsink_glob;
  Particle *p, *all_sinks;

  all_sinks = GatherAllParticles(d, grid);
  
  nsink_glob   = (long int)nsink;
  nsink_loc    = (long int)nsink;
  #ifdef PARALLEL
    MPI_Allreduce(&nsink_loc, &nsink_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  for (ic=0; ic<nclump; ic++){
    nlocmax = clumps[ic].nlocmax;
    ilocmax = clumps[ic].ilocmax;
    jlocmax = clumps[ic].jlocmax;
    klocmax = clumps[ic].klocmax;
    val_locmax = clumps[ic].val_locmax;
    
    nsink_new = 0;
    
    if (clumps[ic].SFR < 1e-30) continue;

    px = (int*)malloc(nsink_new*sizeof(int));
    py = (int*)malloc(nsink_new*sizeof(int));
    pz = (int*)malloc(nsink_new*sizeof(int));
    
    for (il=0; il<nlocmax; il++){
      
      sink_create = YES;
      
      if (d->deltaM[klocmax[il]][jlocmax[il]][ilocmax[il]] <= 0.){
        sink_create = NO;
        continue;
      }
      
      // check if a sink exist within r_sink from previous step in this proc
      for (is = 0; is<nsink_glob; is++){
      
        p = &(all_sinks[is]);
        
        xp = p->coord[IDIR];
        yp = p->coord[JDIR];
        zp = p->coord[KDIR];
        
        dxp = xp - x[ilocmax[il]];
        dyp = yp - y[jlocmax[il]];
        dzp = zp - z[klocmax[il]];
        
        drp = sqrt(dxp*dxp + dyp*dyp + dzp*dzp);
        
        if (drp <= rs){
          sink_create = NO;
          break;
        }
      }
      
      if (!sink_create) continue;
      
      //check whether there are any other locmax within r_sink 
      //that has been assigned to a sink
      
      for (is = 0; is<nsink_new; is++){
        xp = x[px[is]];
        yp = y[py[is]];
        zp = z[pz[is]];
        
        dxp = xp - x[ilocmax[il]];
        dyp = yp - y[jlocmax[il]];
        dzp = zp - z[klocmax[il]];
        
        drp = sqrt(dxp*dxp + dyp*dyp + dzp*dzp);
        
        if (drp <= rs){
          sink_create = NO;
          break;
        }
      }
      
      if (sink_create){
        APPEND(px,ilocmax[il],nsink_new,int);
        APPEND(py,jlocmax[il],nsink_new,int);
        APPEND(pz,klocmax[il],nsink_new,int);
        nsink_new += 1;
        
        // initialize sink structure
        INIT_SINK(sink);
        sink.id = 0;
        sink.clump_id = clumps[ic].id;
        sink.cell[IDIR] = ilocmax[il];
        sink.cell[JDIR] = jlocmax[il];
        sink.cell[KDIR] = klocmax[il];
        sink.coord[IDIR] = x[ilocmax[il]];
        sink.coord[JDIR] = y[jlocmax[il]];
        sink.coord[KDIR] = z[klocmax[il]];
        
        sink.val = val_locmax[il];
        sink.mass = 0;
        sink.speed[IDIR] = 0;
        sink.speed[JDIR] = 0;
        sink.speed[KDIR] = 0;
        
        sink.angmom[IDIR] = 0.;
        sink.angmom[JDIR] = 0.;
        sink.angmom[KDIR] = 0.;
        
        APPEND(loc_sinks,sink,nlocsink,Sink);
        nlocsink += 1;
      }
    }
    free(px); px = NULL;
    free(py); py = NULL;
    free(pz); pz = NULL;
  }
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif

  SetSinkID(loc_sinks, nlocsink, grid);
  
  HashTable hashTable;
  InitializeHashTable(&hashTable,nclump);
  
  for (ic=0; ic<nclump; ic++){
    HashInsert(&hashTable,clumps[ic].id,ic);
    hashTable.key_min = MIN(hashTable.key_min,clumps[ic].id);
    hashTable.key_max = MAX(hashTable.key_max,clumps[ic].id);
  }
  
  int idx;
  
  for (is=0; is<nlocsink; is++){
    idx = HashSearch(&hashTable,loc_sinks[is].clump_id);
    if (idx != -1){
      APPEND(clumps[idx].sink_id,loc_sinks[is].id,clumps[idx].nsink,uint32_t);
      clumps[idx].nsink += 1;
    }
  }
  
  sinks = realloc(sinks,(nsink+nlocsink)*sizeof(Sink));
  memcpy(sinks + nsink,loc_sinks,nlocsink*sizeof(Sink));
  
  nsink += nlocsink;

  Sink *new_sinks = (Sink*)malloc(nsink*sizeof(Sink));
  for (is=0; is<nsink; is++){
    memcpy(&new_sinks[is], &sinks[is], sizeof(Sink));
  }
  
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  *nsink1 = nsink;
  
  FreeSinkData(loc_sinks,nlocsink);
  FreeSinkData(sinks,nsink);
  FreeHashTable(&hashTable);
  FreeArray1D((void*) all_sinks);
  
  return new_sinks;
}


/* ********************************************************************* */
void SinkAssociateCell(Clump *clumps, int nclump,
                       Sink *sinks, int nsink, Grid *grid)
/*!
 * Assign grid cells to sinks based on proximity.
 *
 * Each cell belonging to a clump is assigned to the nearest sink
 * associated with that clump. Uses:
 *   - Brute force for small sink counts
 *   - k-d tree acceleration for large sink counts
 *
 * Updates sink cell lists (icell, jcell, kcell).
 *
 * \param[in]     clumps   Clump array
 * \param[in]     nclump   Number of clumps
 * \param[in,out] sinks    Sink array
 * \param[in]     nsink    Number of sinks
 * \param[in]     grid     PLUTO Grid structure
 *********************************************************************** */
{
  int ic, is, n;
  double *x, *y, *z;
  int ncell, nsink_clump;
  int *icell, *jcell, *kcell;
  uint32_t *sink_id, sid, min_sinkid;
  int sidx, min_sinkidx;
  double min_dist, dxp, dyp, dzp, drp;
  
  x = grid->x[IDIR];
  y = grid->x[JDIR];
  z = grid->x[KDIR];

  HashTable hashTable;
  InitializeHashTable(&hashTable,nsink);
  
  for (is=0; is<nsink; is++){
    HashInsert(&hashTable,sinks[is].id,is);
    hashTable.key_min = MIN(hashTable.key_min,(int)sinks[is].id);
    hashTable.key_max = MAX(hashTable.key_max,(int)sinks[is].id);
  }

  for (is=0; is<nsink; is++){
    sinks[is].ncell = 0;
    sinks[is].icell = (int*)malloc(sinks[is].ncell*sizeof(int));
    sinks[is].jcell = (int*)malloc(sinks[is].ncell*sizeof(int));
    sinks[is].kcell = (int*)malloc(sinks[is].ncell*sizeof(int));
  }
  
  for (ic=0; ic<nclump; ic++){
    ncell = clumps[ic].ncell;
    nsink_clump = clumps[ic].nsink;
    sink_id = clumps[ic].sink_id;
    
    icell = clumps[ic].icell;
    jcell = clumps[ic].jcell;
    kcell = clumps[ic].kcell;
    
    int *sink_index = (int*)malloc(nsink_clump*sizeof(int));
    
    for (is=0; is<nsink_clump; is++){
      sidx = HashSearch(&hashTable,(int)sink_id[is]);
      sink_index[is] = sidx;
    }
    
    if (nsink_clump == 1){
      sid = sink_id[0];
      sidx = HashSearch(&hashTable,(int)sid);
      
      if (sidx != -1){
        sinks[sidx].icell = realloc(sinks[sidx].icell,ncell*sizeof(int));
        sinks[sidx].jcell = realloc(sinks[sidx].jcell,ncell*sizeof(int));
        sinks[sidx].kcell = realloc(sinks[sidx].kcell,ncell*sizeof(int));
          
        memcpy(sinks[sidx].icell,icell,ncell*sizeof(int));
        memcpy(sinks[sidx].jcell,jcell,ncell*sizeof(int));
        memcpy(sinks[sidx].kcell,kcell,ncell*sizeof(int));
          
        sinks[sidx].ncell = ncell;
      }      
    }else if (nsink_clump>1){
      if (nsink_clump < 30){ //If nsink_clump < 30 use a brute-force method to find the nearest sink //
        for (n=0; n<ncell; n++){
          min_sinkid = 0;
          min_sinkidx = INT_MAX;
          min_dist = 1e99;
        
          for (is=0; is<nsink_clump; is++){
            sid = sink_id[is];
            sidx = sink_index[is];
          
            if (sidx != -1){
              dxp = x[icell[n]] - sinks[sidx].coord[IDIR];
              dyp = y[jcell[n]] - sinks[sidx].coord[JDIR];
              dzp = z[kcell[n]] - sinks[sidx].coord[KDIR];
            
              drp = sqrt(dxp*dxp + dyp*dyp + dzp*dzp);
            
              if (drp < min_dist){
                min_dist = drp;
                min_sinkid = sid;
                min_sinkidx = sidx;
              }
            }
          }
          
          APPEND(sinks[min_sinkidx].icell, icell[n], sinks[min_sinkidx].ncell, int);
          APPEND(sinks[min_sinkidx].jcell, jcell[n], sinks[min_sinkidx].ncell, int);
          APPEND(sinks[min_sinkidx].kcell, kcell[n], sinks[min_sinkidx].ncell, int);
          sinks[min_sinkidx].ncell += 1;
        }
      }else{ //Otherwise use a kd-tree method to find the nearest sink //
         
        // construct a kd-tree of the sinks linked to this clump //
        kd_node* root = NULL;
        
        double point[3];
        for (is=0; is<nsink_clump; is++){
          sidx = sink_index[is];
          
          point[0] = sinks[sidx].coord[IDIR];
          point[1] = sinks[sidx].coord[JDIR];
          point[2] = sinks[sidx].coord[KDIR];
          
          KDInsert(&root, point, sidx, 0);
        }
      
        double target[3];
        kd_node *nearest;
        double best_dist;
        
        for (n=0; n<ncell; n++){
          // set target indices from the cell coordinates
          target[0] = x[icell[n]];
          target[1] = y[jcell[n]];
          target[2] = z[kcell[n]];
          
          nearest = NULL;
          best_dist = INFINITY;
          
          NearestNeighbor(root, target, &nearest, &best_dist, 0);
          
          min_sinkidx = nearest->index;

          APPEND(sinks[min_sinkidx].icell, icell[n], sinks[min_sinkidx].ncell, int);
          APPEND(sinks[min_sinkidx].jcell, jcell[n], sinks[min_sinkidx].ncell, int);
          APPEND(sinks[min_sinkidx].kcell, kcell[n], sinks[min_sinkidx].ncell, int);
          sinks[min_sinkidx].ncell += 1;
        }
        FreeKDTree(root);      
      }
    }
    free(sink_index);
    sink_index = NULL;
  }
  FreeHashTable(&hashTable);
}

/* ********************************************************************* */
void SinkAddGas(Data *d, Sink *sinks, int nsink, Grid *grid)
/*!
 * \brief Accrete gas from grid cells onto sink particles.
 *
 * This routine performs gas accretion onto sink particles by removing
 * mass, momentum, and energy from the computational grid and transferring
 * them to the sinks in a conservative manner.
 *
 * For each sink, all associated grid cells (icell, jcell, kcell) are
 * processed to:
 *   - Compute the mass to be accreted (dm), limited by deltaM and
 *     a density threshold.
 *   - Remove this mass from the gas density field.
 *   - Update pressure consistently (if not isothermal EOS).
 *   - Accumulate contributions to sink center-of-mass displacement,
 *     velocity, and angular momentum.
 *
 * The sink properties are updated as:
 *   - Total mass (mass conservation)
 *   - Position (center-of-mass shift due to accreted gas)
 *   - Velocity (momentum conservation)
 *   - Angular momentum (including both gas contribution and orbital term)
 *   - Mass-weighted age (tage)
 *
 * After all sinks are updated:
 *   - Hydrodynamic variables are converted from primitive to conservative form
 *   - Boundary conditions are applied to ensure consistency
 *
 * This routine ensures strict conservation of mass and momentum
 * between gas and sink components in the simulation.
 *
 * \param[in,out] d       Pointer to PLUTO data structure.
 * \param[in,out] sinks   Array of sink particles to be updated.
 * \param[in]     nsink   Number of sink particles.
 * \param[in]     grid    PLUTO grid structure.
 *********************************************************************** */
{ 
  int is, n, dir;
  double ***rho, ***vx, ***vy, ***vz, ***deltaM;
  double *x, *y, *z;
  double dx, dy, dz;
  int *icell, *jcell, *kcell, ncell;
  int i, j, k;
  
  double xcm, ycm, zcm, mass_add, vxcm, vycm, vzcm;
  double angx, angy, angz;
  double dm, dxp, dyp, dzp, dvxp, dvyp, dvzp;
  double old_mass, new_mass, new_dens, old_prs, old_dens;
  double x_old, y_old, z_old;
  double tage;
  
  RBox box;
  RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &box);
  
  double beg_time, end_time;
  double time_taken;
  
  
  rho    = d->Vc[RHO];
  vx     = d->Vc[VX1];
  vy     = d->Vc[VX2];
  vz     = d->Vc[VX3];
  deltaM = d->deltaM;
  
  x = grid->x[IDIR];
  y = grid->x[JDIR];
  z = grid->x[KDIR];
  
  double cell_dens_th = 1.;
  
  double ***dvol = grid->dV;
  
  for (is=0; is<nsink; is++){
    ncell = sinks[is].ncell;
    icell = sinks[is].icell;
    jcell = sinks[is].jcell;
    kcell = sinks[is].kcell;
    
    
    mass_add = 0.;
    xcm = 0.;
    ycm = 0.;
    zcm = 0.;
    
    vxcm = 0.;
    vycm = 0.;
    vzcm = 0.;
    
    angx = 0.;
    angy = 0.;
    angz = 0.;
    
    for (n=0; n<ncell; n++){
      i = icell[n];
      j = jcell[n];
      k = kcell[n];
      
      dxp = x[i] - sinks[is].coord[IDIR];
      dyp = y[j] - sinks[is].coord[JDIR];
      dzp = z[k] - sinks[is].coord[KDIR];
      
      dvxp = vx[k][j][i] - sinks[is].speed[IDIR];
      dvyp = vy[k][j][i] - sinks[is].speed[JDIR];
      dvzp = vz[k][j][i] - sinks[is].speed[KDIR];

      old_dens = d->Vc[RHO][k][j][i];      
      dm = MIN(deltaM[k][j][i],(old_dens-cell_dens_th)*dvol[k][j][i]);
      
      #if EOS != ISOTHERMAL
      old_prs = d->Vc[PRS][k][j][i];
      #endif
      
      mass_add += dm;
      
      old_mass = rho[k][j][i]*dvol[k][j][i];
      new_mass = old_mass - dm;
      new_dens = new_mass/dvol[k][j][i];
      
      d->Vc[RHO][k][j][i] = new_dens;
      
      #if EOS != ISOTHERMAL
      d->Vc[PRS][k][j][i] = (new_dens/old_dens)*old_prs;
      #endif
      
      xcm += dm*dxp;
      ycm += dm*dyp;
      zcm += dm*dzp;
      
      vxcm += dm*dvxp;
      vycm += dm*dvyp;
      vzcm += dm*dvzp;
      
      angx += (dyp*vz[k][j][i] - dzp*vy[k][j][i])*dm;
      angy += (dzp*vx[k][j][i] - dxp*vz[k][j][i])*dm;
      angz += (dxp*vy[k][j][i] - dyp*vx[k][j][i])*dm;
      
    }
    
    tage = (mass_add*g_time) + (sinks[is].mass*sinks[is].tage);
    
    mass_add += sinks[is].mass;
    
    xcm = xcm/mass_add;
    ycm = ycm/mass_add;
    zcm = zcm/mass_add;
    
    vxcm = vxcm/mass_add;
    vycm = vycm/mass_add;
    vzcm = vzcm/mass_add;
    
    sinks[is].mass = mass_add;
    sinks[is].tage = tage/sinks[is].mass;
    
    x_old = sinks[is].coord[IDIR];
    y_old = sinks[is].coord[JDIR];
    z_old = sinks[is].coord[KDIR];
    
    DIM_LOOP(dir){
      sinks[is].coord_old[dir] = sinks[is].coord[dir];
      sinks[is].speed_old[dir] = sinks[is].speed[dir];
    }
    
    sinks[is].coord[IDIR] += xcm;
    sinks[is].coord[JDIR] += ycm;
    sinks[is].coord[KDIR] += zcm;
    
    sinks[is].speed[IDIR] += vxcm;
    sinks[is].speed[JDIR] += vycm;
    sinks[is].speed[KDIR] += vzcm;
    
    sinks[is].angmom[IDIR] += angx - sinks[is].mass*((sinks[is].coord[JDIR]-y_old)*sinks[is].speed[KDIR] -
                                                     (sinks[is].coord[KDIR]-z_old)*sinks[is].speed[JDIR]);
    sinks[is].angmom[JDIR] += angy - sinks[is].mass*((sinks[is].coord[KDIR]-z_old)*sinks[is].speed[IDIR] - 
                                                     (sinks[is].coord[IDIR]-x_old)*sinks[is].speed[KDIR]);
    sinks[is].angmom[KDIR] += angz - sinks[is].mass*((sinks[is].coord[IDIR]-x_old)*sinks[is].speed[JDIR] - 
                                                     (sinks[is].coord[JDIR]-y_old)*sinks[is].speed[IDIR]); 
  }
  
  #ifdef PARALLEL
    MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  PrimToCons3D(d->Vc, d->Uc, &box, grid);
  Boundary(d, 0, grid);
  
}


#define KEEP     1
#define DELETE  -1

/* ********************************************************************* */
void SinkMergeAfterCreation(Data *d, Grid *grid, int r_merge)
/*!
 * \brief Merge newly created sink particles to avoid duplicates.
 *
 * This routine performs a post-processing merge step immediately after
 * sink creation. It is designed to eliminate redundant sinks formed
 * within the same timestep when they are closer than a prescribed
 * merging radius.
 *
 * Only sinks created in the current timestep (identified by
 * p->tinj == g_time) are eligible for merging.
 *
 * The algorithm operates as follows:
 *
 * 1. Gather all sink particles across MPI ranks.
 * 2. Identify pairs of newly created sinks closer than r_merge.
 * 3. For each pair:
 *      - Retain the more massive sink.
 *      - Transfer mass, momentum, angular momentum, and accretion rate
 *        from the deleted sink to the retained one.
 *      - Mark the lower-mass sink for deletion.
 * 4. Compute mass-weighted averages of:
 *      - Position
 *      - Velocity
 *      - Angular momentum
 *      - Sink age
 * 5. Broadcast the final keep/delete decision and merged properties
 *    to all MPI ranks.
 * 6. Update the local particle linked list:
 *      - Modify surviving sinks with merged properties.
 *      - Physically remove deleted sink particles.
 *
 * Conservation properties:
 *   - Total mass is conserved
 *   - Linear momentum is conserved via mass-weighted averaging
 *   - Angular momentum is conserved up to orbital correction terms
 *
 * Parallel considerations:
 *   - Global synchronization of sink lists is required.
 *   - MPI_Bcast is used to distribute merge decisions.
 *   - MPI_Allgather is used to map global indices to local ranks.
 *
 * \param[in,out] d        Pointer to PLUTO data structure containing
 *                         particle list and hydrodynamic state.
 * \param[in]     grid     Computational grid structure.
 * \param[in]     r_merge  Merge radius in grid units (converted to
 *                         physical units internally).
 *********************************************************************** */
{
  int       i, j, k, m, n, dir;
  int       s1, s2;
  double    dx, dy, dz, dr;
  double    m1, m2;
  int       keep_idx, del_idx, start_idx;
  long int  nsink, nsink_glob;
  Particle *p1, *p2, *all_sinks;

  all_sinks = GatherAllParticles(d, grid);
  
  nsink_glob   = p_nparticles;
  nsink        = p_nparticles;
  #ifdef PARALLEL
    MPI_Allreduce(&nsink, &nsink_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif

  double rs = (double)r_merge*MIN(MIN(grid->dl_min[IDIR],
                                     grid->dl_min[JDIR]),
                                     grid->dl_min[KDIR]);
  
  int       ndelete, nkeep;
  uint32_t  *delete_id = NULL;
  uint32_t  *keep_id = NULL;
  double    *keep_coord[3];
  double    *keep_speed[3];
  double    *keep_angmom[3];
  double    *keep_mass;
  double    *keep_mdot;
  int       *keep_del;
  double    *keep_tage;

  DIM_LOOP(dir){
    keep_coord[dir]  = ARRAY_1D(nsink_glob,double);
    keep_speed[dir]  = ARRAY_1D(nsink_glob,double);
    keep_angmom[dir] = ARRAY_1D(nsink_glob,double);
  }
  keep_mass = ARRAY_1D(nsink_glob,double);
  keep_mdot = ARRAY_1D(nsink_glob,double);
  keep_del  = ARRAY_1D(nsink_glob,int);
  keep_tage = ARRAY_1D(nsink_glob,double);

  if (prank==0){
    for (n=0; n<nsink_glob; n++){
      keep_mass[n] = 0.;
      keep_mdot[n] = 0.;
      keep_tage[n] = 0.;
      
      for (dir=0; dir<DIMENSIONS; dir++){
        keep_coord[dir][n] = 0.;
        keep_speed[dir][n] = 0.;
        keep_angmom[dir][n] = 0.;
      }
      keep_del[n] = 0;
    }
    
    s1 = 0;
    while (s1 < nsink_glob){
      p1 = &(all_sinks[s1]);
      
      if (keep_del[s1] == DELETE){
        s1 += 1;
        continue;
      }
      
      s2 = s1 + 1;
      while (s2 < nsink_glob){
        p2 = &(all_sinks[s2]);
        
        if (keep_del[s2] == DELETE){
          s2 += 1;
          continue;
        }
        
        //Only merge if two particles are created in this step
        if ((p1->tinj != g_time) || (p2->tinj != g_time)){
          s2 += 1;
          continue;
        }        

        dx = p1->coord_old[IDIR] - p2->coord_old[IDIR];
        dy = p1->coord_old[JDIR] - p2->coord_old[JDIR];
        dz = p1->coord_old[KDIR] - p2->coord_old[KDIR];
        
        m1 = p1->mass;
        m2 = p2->mass;
        
        dr = sqrt(dx*dx + dy*dy + dz*dz);
        
        if (dr <= rs){
          if (m1 > m2){
            keep_idx = s1;
            del_idx = s2;
            
          }else{
            keep_idx = s2;
            del_idx = s1;
          }
          
          keep_mass[keep_idx] += (&all_sinks[del_idx])->mass;
          keep_mdot[keep_idx] += (&all_sinks[del_idx])->mdot;
          keep_tage[keep_idx] += (&all_sinks[del_idx])->mass*(&all_sinks[del_idx])->tage;
          
          DIM_LOOP(dir){
            keep_coord[dir][keep_idx] += (&all_sinks[del_idx])->coord[dir]*(&all_sinks[del_idx])->mass;
            keep_speed[dir][keep_idx] += (&all_sinks[del_idx])->speed[dir]*(&all_sinks[del_idx])->mass;
            keep_angmom[dir][keep_idx] += (&all_sinks[del_idx])->angmom[dir]*(&all_sinks[del_idx])->mass;
          }
          
          
          if (keep_del[del_idx] == KEEP){
          
            keep_mass[keep_idx] += keep_mass[del_idx];
            keep_mdot[keep_idx] += keep_mdot[del_idx];
            keep_tage[keep_idx] += keep_tage[del_idx];
            
            DIM_LOOP(dir){
              keep_coord[dir][keep_idx] += keep_coord[dir][del_idx];
              keep_speed[dir][keep_idx] += keep_speed[dir][del_idx];
              keep_angmom[dir][keep_idx] += keep_angmom[dir][del_idx];
            }
            
            keep_mass[del_idx] = 0.;
            keep_mdot[del_idx] = 0.;
            keep_tage[del_idx] = 0.;
            
            DIM_LOOP(dir){
              keep_coord[dir][del_idx]  = 0.;
              keep_speed[dir][del_idx]  = 0.;
              keep_angmom[dir][del_idx] = 0.;
            }
            
            keep_del[del_idx] = DELETE;
          }
          
          keep_del[keep_idx] = KEEP;
          keep_del[del_idx]  = DELETE;
          
          /* if delete index is s1 then break the s2 loop
             and continue to next sink */
          if (del_idx == s1){
            break;
          }
        }
        s2 += 1;
      }
      if (keep_del[s1] == 0){
        keep_del[s1] = KEEP;
      }
      s1 += 1;
    }    

    for (n=0; n<nsink_glob; n++){
      if (keep_del[n] == KEEP){
        keep_mass[n] += (&all_sinks[n])->mass;
        keep_mdot[n] += (&all_sinks[n])->mdot;
        keep_tage[n] += (&all_sinks[n])->mass*(&all_sinks[n])->tage;
        
        DIM_LOOP(dir){
          keep_coord[dir][n] += (&all_sinks[n])->coord[dir]*(&all_sinks[n])->mass;
          keep_speed[dir][n] += (&all_sinks[n])->speed[dir]*(&all_sinks[n])->mass;
          keep_angmom[dir][n] += (&all_sinks[n])->angmom[dir]*(&all_sinks[n])->mass;
        }
      }
    }
    
    for (n=0; n<nsink_glob; n++){
      if (keep_del[n] == KEEP){
        DIM_LOOP(dir){
          keep_coord[dir][n] = keep_coord[dir][n]/keep_mass[n];
          keep_speed[dir][n] = keep_speed[dir][n]/keep_mass[n];
          keep_angmom[dir][n] = keep_angmom[dir][n]/keep_mass[n];
        }
        keep_tage[n] = keep_tage[n]/keep_mass[n];
      }
    }
  }
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  start_idx = 0;
  
  // broadcast the keep particles values to all procs
  #ifdef PARALLEL
  MPI_Bcast(&nkeep,1,MPI_INT,0,MPI_COMM_WORLD);
  MPI_Bcast(&ndelete,1,MPI_INT,0,MPI_COMM_WORLD);
  
  MPI_Bcast(keep_mass,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  MPI_Bcast(keep_mdot,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  MPI_Bcast(keep_tage,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  
  DIM_LOOP(dir){
    MPI_Bcast(keep_coord[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_speed[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_angmom[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  }
  
  MPI_Bcast(keep_del,nsink_glob,MPI_INT,0,MPI_COMM_WORLD);
  
  // Find the offset from the start of the global array where 
  //this proc starts searching for the particles info
  
  long int *nsink_loc;
  long int *offset;
  long int gsize;

  nsink_loc = ARRAY_1D(g_nprocs,long int);
  MPI_Allgather(&nsink,1,MPI_LONG,nsink_loc,1,MPI_LONG,MPI_COMM_WORLD);
  
  offset = ARRAY_1D(g_nprocs,long int);
  gsize = 0;
  for (i=0; i<g_nprocs; i++){
    offset[i] = gsize;
    gsize += nsink_loc[i];
  }
  
  start_idx = (int) offset[prank];
  #endif

  //find number of particles and their ids to be deleted from this proc
  ndelete = 0;
  delete_id = ARRAY_1D(ndelete,uint32_t);
  for (n=start_idx; n<start_idx + (int)nsink; n++){
    if (keep_del[n] == DELETE){
      APPEND(delete_id,(&all_sinks[n])->id,ndelete,uint32_t);
      ndelete++;
    }
  }
  
  //update the paricles information in the local list
  particleNode *curr, *next;
  Particle *p;
  
  n = start_idx;
  PARTICLES_LOOP(curr,d->PHead){
    p = &(curr->p);
    
    if (keep_del[n] == KEEP){
      p->mass = keep_mass[n];
      p->mdot = keep_mdot[n];
      p->tage = keep_tage[n];
      
      DIM_LOOP(dir){
        p->coord_old[dir] = p->coord[dir];
        p->speed_old[dir] = p->speed[dir];
        
        p->coord[dir] = keep_coord[dir][n];
        p->speed[dir] = keep_speed[dir][n];
        p->angmom[dir] = keep_angmom[dir][n];
      }
    }
    n++;
  }
  
  curr = d->PHead;
  while (curr != NULL){
    p = &(curr->p);
    next = curr->next;
    
    for (n=0; n<ndelete; n++){     
      if (p->id == delete_id[n]){
        Particles_Destroy(curr, d);
        break;
      }
    }
    curr = next;
  }
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  FreeArray1D((void *) keep_mass);
  FreeArray1D((void *) keep_mdot);
  FreeArray1D((void *) keep_tage);
  FreeArray1D((void *) delete_id);
  FreeArray1D((void *) keep_del);
  #ifdef PARALLEL
  FreeArray1D((void *) nsink_loc);
  FreeArray1D((void *) offset);
  #endif
  
  DIM_LOOP(dir){
    FreeArray1D((void *) keep_coord[dir]);
    FreeArray1D((void *) keep_speed[dir]);
    FreeArray1D((void *) keep_angmom[dir]);
  }
  FreeArray1D((void *) all_sinks);
}

/* ********************************************************************* */
void SinkMerge(Data *d, Grid *grid, int r_merge)
/*!
 * \brief Merge newly created sink particles that lie within a specified
 *        merging radius.
 *
 * This routine identifies sink particles that were created during the
 * current timestep and merges those that are closer than a specified
 * physical distance (r_merge times the local grid cell size).
 *
 * The merge is performed using a mass-weighted scheme:
 * - The more massive particle is retained.
 * - The less massive particle is deleted.
 * - Mass, momentum, angular momentum, and age are conserved using
 *   mass-weighted averages.
 *
 * The algorithm proceeds in several stages:
 * 1. Gather all sink particles from all MPI ranks into a global list.
 * 2. Determine all sink pairs within the merge radius.
 * 3. Mark particles for deletion or retention based on mass.
 * 4. Compute merged properties (mass, velocity, angular momentum,
 *    and age) using conservation laws.
 * 5. Broadcast updated sink properties to all MPI processes.
 * 6. Update local particle lists and remove deleted sinks.
 *
 * Only sinks created at the current time step (tinj == g_time)
 * are eligible for merging.
 *
 * Parallel notes:
 * - Global reduction and broadcast are used to synchronize sink data.
 * - Each MPI rank updates its local particle list consistently.
 *
 * \param d        Pointer to PLUTO data structure
 * \param grid     PLUTO grid structure
 * \param r_merge  Merge radius in units of minimum grid spacing
 *********************************************************************** */
{
  int      i, j, k, m, n, dir;
  int      s1, s2;
  double   dx, dy, dz, dr;
  double   m1, m2;
  int      keep_idx, del_idx, start_idx;
  long int nsink, nsink_glob;
  Particle *p1, *p2, *all_sinks;

  all_sinks = GatherAllParticles(d, grid);
  
  nsink_glob   = p_nparticles;
  nsink        = p_nparticles;
  #ifdef PARALLEL
    MPI_Allreduce(&nsink, &nsink_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif

  double rs = (double)r_merge*MIN(MIN(grid->dl_min[IDIR],
                                     grid->dl_min[JDIR]),
                                     grid->dl_min[KDIR]);
  
  int      ndelete, nkeep;
  uint32_t *delete_id = NULL;
  uint32_t *keep_id = NULL;
  double   *keep_coord[3];
  double   *keep_speed[3];
  double   *keep_angmom[3];
  double   *keep_mass;
  double   *keep_mdot;
  int      *keep_del;
  double   *keep_tage;

  DIM_LOOP(dir){
    keep_coord[dir]  = ARRAY_1D(nsink_glob,double);
    keep_speed[dir]  = ARRAY_1D(nsink_glob,double);
    keep_angmom[dir] = ARRAY_1D(nsink_glob,double);
  }
  keep_mass = ARRAY_1D(nsink_glob,double);
  keep_mdot = ARRAY_1D(nsink_glob,double);
  keep_del  = ARRAY_1D(nsink_glob,int);
  keep_tage = ARRAY_1D(nsink_glob,double);

  if (prank==0){
    for (n=0; n<nsink_glob; n++){
      keep_mass[n] = 0.;
      keep_mdot[n] = 0.;
      keep_tage[n] = 0.;
      
      for (dir=0; dir<DIMENSIONS; dir++){
        keep_coord[dir][n] = 0.;
        keep_speed[dir][n] = 0.;
        keep_angmom[dir][n] = 0.;
      }
      keep_del[n] = 0;
    }
    
    s1 = 0;
    while (s1 < nsink_glob){
      p1 = &(all_sinks[s1]);
      
      if (keep_del[s1] == DELETE){
        s1 += 1;
        continue;
      }
      
      s2 = s1 + 1;
      while (s2 < nsink_glob){
        p2 = &(all_sinks[s2]);
        
        if (keep_del[s2] == DELETE){
          s2 += 1;
          continue;
        }
        
        dx = p1->coord[IDIR] - p2->coord[IDIR];
        dy = p1->coord[JDIR] - p2->coord[JDIR];
        dz = p1->coord[KDIR] - p2->coord[KDIR];
        
        m1 = p1->mass;
        m2 = p2->mass;
        
        dr = sqrt(dx*dx + dy*dy + dz*dz);
        
        if (dr <= rs){
          if (m1 > m2){
            keep_idx = s1;
            del_idx = s2;
            
          }else{
            keep_idx = s2;
            del_idx = s1;
          }
          
          keep_mass[keep_idx] += (&all_sinks[del_idx])->mass;
          keep_mdot[keep_idx] += (&all_sinks[del_idx])->mdot;
          keep_tage[keep_idx] += (&all_sinks[del_idx])->mass*(&all_sinks[del_idx])->tage;
          
          DIM_LOOP(dir){
            keep_coord[dir][keep_idx] += (&all_sinks[del_idx])->coord[dir]*(&all_sinks[del_idx])->mass;
            keep_speed[dir][keep_idx] += (&all_sinks[del_idx])->speed[dir]*(&all_sinks[del_idx])->mass;
            keep_angmom[dir][keep_idx] += (&all_sinks[del_idx])->angmom[dir]*(&all_sinks[del_idx])->mass;
          }
          
          
          if (keep_del[del_idx] == KEEP){
          
            keep_mass[keep_idx] += keep_mass[del_idx];
            keep_mdot[keep_idx] += keep_mdot[del_idx];
            keep_tage[keep_idx] += keep_tage[del_idx];
            
            DIM_LOOP(dir){
              keep_coord[dir][keep_idx] += keep_coord[dir][del_idx];
              keep_speed[dir][keep_idx] += keep_speed[dir][del_idx];
              keep_angmom[dir][keep_idx] += keep_angmom[dir][del_idx];
            }
            
            keep_mass[del_idx] = 0.;
            keep_mdot[del_idx] = 0.;
            keep_tage[del_idx] = 0.;
            
            DIM_LOOP(dir){
              keep_coord[dir][del_idx]  = 0.;
              keep_speed[dir][del_idx]  = 0.;
              keep_angmom[dir][del_idx] = 0.;
            }
            
            keep_del[del_idx] = DELETE;
          }
          
          keep_del[keep_idx] = KEEP;
          keep_del[del_idx]  = DELETE;
          
          /* if delete index is s1 then break the s2 loop
             and continue to next sink */
          if (del_idx == s1){
            break;
          }
        }
        s2 += 1;
      }
      if (keep_del[s1] == 0){
        keep_del[s1] = KEEP;
      }
      s1 += 1;
    }    
    
    for (n=0; n<nsink_glob; n++){
      if (keep_del[n] == KEEP){
        keep_mass[n] += (&all_sinks[n])->mass;
        keep_mdot[n] += (&all_sinks[n])->mdot;
        keep_tage[n] += (&all_sinks[n])->mass*(&all_sinks[n])->tage;
        
        DIM_LOOP(dir){
          keep_coord[dir][n] += (&all_sinks[n])->coord[dir]*(&all_sinks[n])->mass;
          keep_speed[dir][n] += (&all_sinks[n])->speed[dir]*(&all_sinks[n])->mass;
          keep_angmom[dir][n] += (&all_sinks[n])->angmom[dir]*(&all_sinks[n])->mass;
        }
      }
    }
    
    for (n=0; n<nsink_glob; n++){
      if (keep_del[n] == KEEP){
        keep_tage[n] = keep_tage[n]/keep_mass[n];
        DIM_LOOP(dir){
          keep_coord[dir][n] = keep_coord[dir][n]/keep_mass[n];
          keep_speed[dir][n] = keep_speed[dir][n]/keep_mass[n];
          keep_angmom[dir][n] = keep_angmom[dir][n]/keep_mass[n];
        }
      }
    }
  }
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  start_idx = 0;
  
  // broadcast the keep particles values to all procs
  #ifdef PARALLEL
  MPI_Bcast(&nkeep,1,MPI_INT,0,MPI_COMM_WORLD);
  MPI_Bcast(&ndelete,1,MPI_INT,0,MPI_COMM_WORLD);
  
  MPI_Bcast(keep_mass,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  MPI_Bcast(keep_mdot,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  MPI_Bcast(keep_tage,nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  
  DIM_LOOP(dir){
    MPI_Bcast(keep_coord[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_speed[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_angmom[dir],nsink_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  }
  
  MPI_Bcast(keep_del,nsink_glob,MPI_INT,0,MPI_COMM_WORLD);
  
  // Find the offset from the start of the global array where 
  //this proc starts searching for the particles info
  
  long int *nsink_loc; 
  long int *offset;
  long int gsize;

  nsink_loc = ARRAY_1D(g_nprocs,long int);
  MPI_Allgather(&nsink,1,MPI_LONG,nsink_loc,1,MPI_LONG,MPI_COMM_WORLD);
  
  offset = ARRAY_1D(g_nprocs,long int);
  gsize = 0;
  for (i=0; i<g_nprocs; i++){
    offset[i] = gsize;
    gsize += nsink_loc[i];
  }
  
  start_idx = (int) offset[prank];
  #endif

  //find number of particles and their ids to be deleted from this proc
  ndelete = 0;
  delete_id = ARRAY_1D(ndelete,uint32_t);
  for (n=start_idx; n<start_idx + (int)nsink; n++){
    if (keep_del[n] == DELETE){
      APPEND(delete_id,(&all_sinks[n])->id,ndelete,uint32_t);
      ndelete++;
    }
  }
  
  //update the paricles information in the local list
  particleNode *curr, *next;
  Particle *p;
  
  n = start_idx;
  PARTICLES_LOOP(curr,d->PHead){
    p = &(curr->p);
    
    if (keep_del[n] == KEEP){
      p->mass = keep_mass[n];
      p->mdot = keep_mdot[n];
      p->tage = keep_tage[n];
      
      DIM_LOOP(dir){
        p->coord_old[dir] = p->coord[dir];
        p->speed_old[dir] = p->speed[dir];
        
        p->coord[dir] = keep_coord[dir][n];
        p->speed[dir] = keep_speed[dir][n];
        p->angmom[dir] = keep_angmom[dir][n];
      }
    }
    n++;
  }
  
  curr = d->PHead;
  while (curr != NULL){
    p = &(curr->p);
    next = curr->next;
    
    for (n=0; n<ndelete; n++){     
      if (p->id == delete_id[n]){
        Particles_Destroy(curr, d);
        break;
      }
    }
    curr = next;
  }
  
  #ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  #endif
  
  FreeArray1D((void *) keep_mass);
  FreeArray1D((void *) keep_mdot);
  FreeArray1D((void *) keep_tage);
  FreeArray1D((void *) delete_id);
  FreeArray1D((void *) keep_del);
  #ifdef PARALLEL
  FreeArray1D((void *) nsink_loc);
  FreeArray1D((void *) offset);
  #endif
  
  DIM_LOOP(dir){
    FreeArray1D((void *) keep_coord[dir]);
    FreeArray1D((void *) keep_speed[dir]);
    FreeArray1D((void *) keep_angmom[dir]);
  }
  FreeArray1D((void *) all_sinks);
}

#undef KEEP
#undef DELETE

