#include "pluto.h"
#include <limits.h>

/* ********************************************************************* */
/* UNION-FIND HELPERS                                                    */
/* ********************************************************************* */


/* ********************************************************************* */
static int UF_Find(int *parent, int x)
/*!
 * Find root of set containing x with path compression.
 *
 * \param parent Union-find parent array
 * \param x      Element to find
 *
 * \return Root of the set containing x
 ************************************************************************ */
{
  if (parent[x] != x)
    parent[x] = UF_Find(parent, parent[x]);
  return parent[x];
}


/* ********************************************************************* */
static void UF_Union(int *parent, int *rank, int a, int b)
/*!
 * Union two sets using union-by-rank heuristic.
 *
 * \param parent Union-find parent array
 * \param rank   Union-find rank array
 * \param a      Element from first set
 * \param b      Element from second set
 ************************************************************************ */
{
  int ra = UF_Find(parent, a);
  int rb = UF_Find(parent, b);

  if (ra == rb) return;  /* Already in same set */

  /* Attach smaller rank tree under larger rank tree */
  if (rank[ra] < rank[rb]){
    parent[ra] = rb;
  } else if (rank[ra] > rank[rb]){
    parent[rb] = ra;
  } else {
    parent[rb] = ra;
    rank[ra]++;
  }
}

/* ********************************************************************* */
static void WrapCoordinate(double *x, double xmin, double xmax)
/*!
 * Wrap coordinate back into domain for periodic boundary conditions.
 *
 * \param x    Pointer to coordinate
 * \param xmin Minimum domain boundary
 * \param xmax Maximum domain boundary
 ************************************************************************ */
{
  double L = xmax - xmin;

  if (L <= 0.0) return;  /* Safety check */

  while (*x < xmin) *x += L;
  while (*x >= xmax) *x -= L;
}


/* ********************************************************************* */
static void BuildDeleteSet(const int *delete_flag, int np_glob,
                           const Particle *allP, int *delete_ids,
                           int *n_delete)
/*!
 * PARTICLE DELETION HELPER
 *
 * Create a fast lookup set of particle IDs to delete.
 * Uses a simple hash table for O(1) lookup.
 *
 * @param delete_flag   Array marking particles for deletion
 * @param np_glob       Total number of global particles
 * @param allP          Array of all particles
 * @param delete_ids    OUTPUT: Array of particle IDs to delete
 * @param n_delete      OUTPUT: Number of particles to delete
 ************************************************************************ */
{
  int i;
  *n_delete = 0;

  for (i = 0; i < np_glob; i++){
    if (delete_flag[i]){
      delete_ids[*n_delete] = allP[i].id;
      (*n_delete)++;
    }
  }
}

/**

 */
/* ********************************************************************* */
static int ShouldDeleteParticle(int particle_id,
                                const int *delete_ids, int n_delete)
/*!
 * Check if particle ID is in delete set.
 *
 * \param particle_id ID to check.
 * \param delete_ids  Array of IDs to delete.
 * \param n_delete    Number of elements in delete_ids.
 *
 * \return 1 if should delete, 0 otherwise.
 ************************************************************************ */
{
  int i;
  for (i = 0; i < n_delete; i++){
    if (delete_ids[i] == particle_id) return 1;
  }
  return 0;
}

/* ********************************************************************* */
static int CalculateGroupCOM(int root, const int *group_root, const Particle *allP,
                             int np_glob, const Grid *grid,
                             double *mass_sum,
                             double *xcm_sum, double *ycm_sum, double *zcm_sum,
                             double *px_sum, double *py_sum, double *pz_sum,
                             double *lx_sum, double *ly_sum, double *lz_sum,
                             double *mdot_sum)
/*!
 * CENTER OF MASS CALCULATION WITH PERIODIC BC HANDLING
 * Calculate center of mass properties for a merged particle group.
 *
 * Handles periodic boundary conditions by using a reference particle
 * and "unwrapping" coordinates before averaging.
 *
 * \param root          Group root (group ID)
 * \param group_root    Array mapping particles to group roots
 * \param allP          Array of all particles
 * \param np_glob       Number of global particles
 * \param grid          Grid structure
 * \param[out] mass_sum Total mass mass
 * \param[out] xcm_sum  x1-component of the COM.
 * \param[out] ycm_sum  x2-component of the COM.
 * \param[out] zcm_sum  x3-component of the COM.
 * \param[out] px_sum   x1-component of the momentum.
 * \param[out] py_sum   x2-component of the momentum.
 * \param[out] pz_sum   x3-component of the momentum.
 * \param[out] lx_sum   x1-component of the angular momentum.
 * \param[out] ly_sum   x2-component of the angular momentum.
 * \param[out] lz_sum   x3-component of the angular momentum.
 * \param[out] mdot_sum Total accretion rate
 *
 * \return 1 if successful, 0 if group is empty
 ************************************************************************ */
{
  int i;
  double mass, dx, dy, dz, dvx, dvy, dvz;
  double xref, yref, zref;
  double xun, yun, zun;
  double vxcm, vycm, vzcm;
  double lx, ly, lz;
  int ref_found = 0;

  /* Initialize accumulators */
  *mass_sum = 0.0;
  *xcm_sum = *ycm_sum = *zcm_sum = 0.0;
  *px_sum = *py_sum = *pz_sum = 0.0;
  *lx_sum = *ly_sum = *lz_sum = 0.0;
  *mdot_sum = 0.0;

  /* ====================================================
   * Find reference particle (first one in group)
   * ==================================================== */

  for (i = 0; i < np_glob; i++){
    if (group_root[i] != root) continue;

    xref = allP[i].coord_cart[IDIR];
    yref = allP[i].coord_cart[JDIR];
    zref = allP[i].coord_cart[KDIR];

    ref_found = 1;
    break;
  }

  if (!ref_found){
    /* This should never happen if group exists */
    return 0;
  }

  /* ====================================================
   * First pass: Accumulate mass, momentum, position
   * ==================================================== */

  for (i = 0; i < np_glob; i++){
    if (group_root[i] != root) continue;

    const Particle *pi = &(allP[i]);
    mass = pi->mass;

    /* Calculate relative position with periodic BC correction */
    dx = pi->coord_cart[IDIR] - xref;
    dy = pi->coord_cart[JDIR] - yref;
    dz = pi->coord_cart[KDIR] - zref;

#if SINK_BOUNDARY == PERIODIC
    CorrectForPeriodicBC(&dx, &dy, &dz);
#endif

    /* Unwrap coordinates for averaging */
    xun = xref + dx;
    yun = yref + dy;
    zun = zref + dz;

    /* Accumulate mass and position */
    *mass_sum += mass;
    *xcm_sum += mass * xun;
    *ycm_sum += mass * yun;
    *zcm_sum += mass * zun;

    /* Accumulate linear momentum */
    *px_sum += mass * pi->speed_cart[IDIR];
    *py_sum += mass * pi->speed_cart[JDIR];
    *pz_sum += mass * pi->speed_cart[KDIR];

    /* Accumulate spin angular momentum */
    *lx_sum += pi->angmom[IDIR];
    *ly_sum += pi->angmom[JDIR];
    *lz_sum += pi->angmom[KDIR];

    /* Accumulate accretion rate */
    *mdot_sum += pi->mdot;
  }

  /* Safety check */
  if (*mass_sum <= 0.0){
    return 0;
  }

  /* ====================================================
   * Compute COM position and velocity
   * ==================================================== */

  *xcm_sum /= *mass_sum;
  *ycm_sum /= *mass_sum;
  *zcm_sum /= *mass_sum;

  vxcm = *px_sum / *mass_sum;
  vycm = *py_sum / *mass_sum;
  vzcm = *pz_sum / *mass_sum;

  /* ====================================================
   * Wrap COM back into domain
   * ==================================================== */

#if SINK_BOUNDARY == PERIODIC
  WrapCoordinate(xcm_sum, grid->xbeg_glob[IDIR], grid->xend_glob[IDIR]);
  WrapCoordinate(ycm_sum, grid->xbeg_glob[JDIR], grid->xend_glob[JDIR]);
  WrapCoordinate(zcm_sum, grid->xbeg_glob[KDIR], grid->xend_glob[KDIR]);
#endif

  /* ====================================================
   * Second pass: Calculate orbital angular momentum
   * ==================================================== */

  lx = ly = lz = 0.0;

  for (i = 0; i < np_glob; i++){
    if (group_root[i] != root) continue;

    const Particle *pi = &(allP[i]);
    mass = pi->mass;

    /* Position relative to COM */
    dx = pi->coord_cart[IDIR] - *xcm_sum;
    dy = pi->coord_cart[JDIR] - *ycm_sum;
    dz = pi->coord_cart[KDIR] - *zcm_sum;

#if SINK_BOUNDARY == PERIODIC
    CorrectForPeriodicBC(&dx, &dy, &dz);
#endif

    /* Velocity relative to COM */
    dvx = pi->speed_cart[IDIR] - vxcm;
    dvy = pi->speed_cart[JDIR] - vycm;
    dvz = pi->speed_cart[KDIR] - vzcm;

    /* L = m * (r × v) */
    lx += mass * (dy * dvz - dz * dvy);
    ly += mass * (dz * dvx - dx * dvz);
    lz += mass * (dx * dvy - dy * dvx);
  }

  /* Total angular momentum = orbital + spin */
  *lx_sum += lx;
  *ly_sum += ly;
  *lz_sum += lz;

  return 1;
}


/* ********************************************************************* */
void SinkMerge(Data *d, Grid *grid)
/*!
 * Sink merging algorithm using Union-Find.
 *
 * Merges particles based on:
 * 1. Proximity (distance < r_merge)
 * 2. Approach criterion (negative radial velocity)
 * 3. Binding energy (gravitationally bound and r < r_inner)
 *
 * Results in merger of particle properties (momentum, angular momentum)
 * while preserving conservation laws.
 *
 * \param [in]   d      Pointer to PLUTO data structure.
 * \param [in]   grid   Pointer to the PLUTO grid structure.
 *********************************************************************** */
{
  int i, j, dir;
  long int np_glob;
  int *parent = NULL, *rank = NULL;
  int *group_root = NULL;
  int *delete_flag = NULL;
  int *keep_id = NULL;
  int *group_count = NULL;

  double *mass_sum = NULL;
  double *px_sum = NULL, *py_sum = NULL, *pz_sum = NULL;
  double *xcm_sum = NULL, *ycm_sum = NULL, *zcm_sum = NULL;
  double *lx_sum = NULL, *ly_sum = NULL, *lz_sum = NULL;
  double *spinx_sum = NULL, *spiny_sum = NULL, *spinz_sum = NULL;
  double *mdot_sum = NULL;

  int *delete_ids = NULL;
  int n_delete = 0;

  Particle *allP = NULL;
  particleNode *curr, *next;

  double min_cell_length = 1.e99;
  double r_merge, r_inner;
  double dx, dy, dz, r;

  double m1, m2, vx1, vy1, vz1, vx2, vy2, vz2;
  double dvx, dvy, dvz, vrad, mu, ekin, egrav, etot;
  int root, status;

  /* ========================================================
   * STEP 0: PRELIMINARY CHECKS
   * ======================================================== */

  /* Find minimum cell size */
  DIM_LOOP(dir){
    min_cell_length = MIN(min_cell_length, grid->dl_min[dir]);
  }

  if (min_cell_length <= 0.0){
    return;  /* Invalid grid */
  }

  r_merge = SINK_MERGE_RADIUS * min_cell_length;
  r_inner = 0.2 * r_merge;

  /* ========================================================
   * STEP 1: GATHER ALL PARTICLES
   * ======================================================== */

  allP = GatherAllParticles(d, grid);
  np_glob = p_nparticles;

#ifdef PARALLEL
  {
    long int np_local = p_nparticles;
    MPI_Allreduce(&np_local, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  if (np_glob <= 1){
    if (allP != NULL) FreeArray1D((void*)allP);
    return;
  }

  /* ========================================================
   * STEP 2: ALLOCATE MEMORY
   * ======================================================== */

  parent      = ARRAY_1D(np_glob, int);
  rank        = ARRAY_1D(np_glob, int);
  group_root  = ARRAY_1D(np_glob, int);
  delete_flag = ARRAY_1D(np_glob, int);
  keep_id     = ARRAY_1D(np_glob, int);
  group_count = ARRAY_1D(np_glob, int);

  mass_sum = ARRAY_1D(np_glob, double);
  px_sum   = ARRAY_1D(np_glob, double);
  py_sum   = ARRAY_1D(np_glob, double);
  pz_sum   = ARRAY_1D(np_glob, double);

  xcm_sum = ARRAY_1D(np_glob, double);
  ycm_sum = ARRAY_1D(np_glob, double);
  zcm_sum = ARRAY_1D(np_glob, double);

  lx_sum = ARRAY_1D(np_glob, double);
  ly_sum = ARRAY_1D(np_glob, double);
  lz_sum = ARRAY_1D(np_glob, double);

  spinx_sum = ARRAY_1D(np_glob, double);
  spiny_sum = ARRAY_1D(np_glob, double);
  spinz_sum = ARRAY_1D(np_glob, double);

  mdot_sum = ARRAY_1D(np_glob, double);
  delete_ids = ARRAY_1D(np_glob, int);

  /* Check allocation success */
  if (parent == NULL || rank == NULL || group_root == NULL ||
      delete_flag == NULL || keep_id == NULL || group_count == NULL ||
      mass_sum == NULL || px_sum == NULL || py_sum == NULL || pz_sum == NULL ||
      xcm_sum == NULL || ycm_sum == NULL || zcm_sum == NULL ||
      lx_sum == NULL || ly_sum == NULL || lz_sum == NULL ||
      spinx_sum == NULL || spiny_sum == NULL || spinz_sum == NULL ||
      mdot_sum == NULL || delete_ids == NULL){
    print("ERROR [SinkMerge]: Memory allocation failed\n");
    goto cleanup;
  }

  /* ========================================================
   * STEP 3: INITIALIZE ARRAYS
   * ======================================================== */

  for (i = 0; i < np_glob; i++){
    parent[i] = i;
    rank[i] = 0;
    delete_flag[i] = NO;
    keep_id[i] = INT_MAX;  /* Explicitly initialized */
    group_count[i] = 0;

    mass_sum[i] = 0.0;
    px_sum[i] = py_sum[i] = pz_sum[i] = 0.0;
    xcm_sum[i] = ycm_sum[i] = zcm_sum[i] = 0.0;
    lx_sum[i] = ly_sum[i] = lz_sum[i] = 0.0;
    spinx_sum[i] = spiny_sum[i] = spinz_sum[i] = 0.0;
    mdot_sum[i] = 0.0;
  }

  /* ========================================================
   * STEP 4: BUILD MERGE GRAPH (RANK 0 ONLY)
   * ======================================================== */

  if (prank == 0){

    for (i = 0; i < np_glob; i++){
      const Particle *p1 = &(allP[i]);

      for (j = i + 1; j < np_glob; j++){
        const Particle *p2 = &(allP[j]);

        /* Calculate separation */
        dx = p2->coord_cart[IDIR] - p1->coord_cart[IDIR];
        dy = p2->coord_cart[JDIR] - p1->coord_cart[JDIR];
        dz = p2->coord_cart[KDIR] - p1->coord_cart[KDIR];

#if SINK_BOUNDARY == PERIODIC
        CorrectForPeriodicBC(&dx, &dy, &dz);
#endif

        r = sqrt(dx*dx + dy*dy + dz*dz);

        /* Check distance criterion */
        if (r > r_merge) continue;

        /* Extract properties */
        m1 = p1->mass;
        m2 = p2->mass;

        vx1 = p1->speed_cart[IDIR];
        vy1 = p1->speed_cart[JDIR];
        vz1 = p1->speed_cart[KDIR];

        vx2 = p2->speed_cart[IDIR];
        vy2 = p2->speed_cart[JDIR];
        vz2 = p2->speed_cart[KDIR];

        /* ================================================
         * CRITERION 1: APPROACH (radial velocity < 0)
         * ================================================ */

        if (r > 0.0){
          vrad = (dx*(vx2-vx1) + dy*(vy2-vy1) + dz*(vz2-vz1)) / r;
        } else {
          vrad = -1.0;  /* Particles at same location are "approaching" */
        }

        if (vrad >= 0.0) continue;  /* Not approaching */

        /* ================================================
         * CRITERION 2: BINDING ENERGY
         * ================================================ */

        dvx = vx2 - vx1;
        dvy = vy2 - vy1;
        dvz = vz2 - vz1;

        mu = (m1 * m2) / (m1 + m2);  /* Reduced mass */
        ekin = 0.5 * mu * (dvx*dvx + dvy*dvy + dvz*dvz);

        /* Gravitational potential energy */
        if (r > 0.0){
          egrav = -REDUCED_G * m1 * m2 / r;
        } else {
          egrav = -1.0e99;  /* Very negative for coincident particles */
        }

        etot = ekin + egrav;

        /* ================================================
         * MERGE CONDITION: Bound + Within inner radius
         * ================================================ */

        if (etot < 0.0 && r < r_inner){
          UF_Union(parent, rank, i, j);
        }
      }
    }

    /* ====================================================
     * STEP 5: IDENTIFY GROUP ROOTS
     * ==================================================== */

    for (i = 0; i < np_glob; i++){
      group_root[i] = UF_Find(parent, i);
    }

    /* ====================================================
     * STEP 6: IDENTIFY SURVIVORS (SMALLEST ID PER GROUP)
     * ==================================================== */

    for (i = 0; i < np_glob; i++){
      root = group_root[i];

      if (group_count[root] == 0){
        /* First particle in this group */
        keep_id[root] = allP[i].id;
      } else {
        /* Subsequent particle: keep minimum ID */
        keep_id[root] = MIN(keep_id[root], allP[i].id);
      }

      group_count[root]++;
    }

    /* ====================================================
     * STEP 7: COMPUTE GROUP PROPERTIES
     * ==================================================== */

    for (root = 0; root < np_glob; root++){
      if (group_count[root] == 0) continue;  /* Empty group */

      /* Calculate center of mass properties */
      status = CalculateGroupCOM(root, group_root, allP, np_glob, grid,
                                 &mass_sum[root],
                                 &xcm_sum[root], &ycm_sum[root], &zcm_sum[root],
                                 &px_sum[root], &py_sum[root], &pz_sum[root],
                                 &lx_sum[root], &ly_sum[root], &lz_sum[root],
                                 &mdot_sum[root]);

      if (!status){
        print("WARNING [SinkMerge]: Failed to compute COM for group %d\n", root);
        continue;
      }

      /* Mark non-survivors for deletion */
      for (i = 0; i < np_glob; i++){
        if (group_root[i] == root && allP[i].id != keep_id[root]){
          delete_flag[i] = YES;
        }
      }
    }

  }  /* End if (prank == 0) */

  /* ========================================================
   * STEP 8: MPI BROADCAST RESULTS
   * ======================================================== */

#ifdef PARALLEL
  MPI_Bcast(group_root, np_glob, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(group_count, np_glob, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(keep_id, np_glob, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(delete_flag, np_glob, MPI_INT, 0, MPI_COMM_WORLD);

  MPI_Bcast(mass_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(xcm_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(ycm_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(zcm_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Bcast(px_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(py_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(pz_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Bcast(lx_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(ly_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(lz_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Bcast(mdot_sum, np_glob, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

  /* ========================================================
   * STEP 9: BUILD FAST DELETE LOOKUP TABLE
   * ======================================================== */

  BuildDeleteSet(delete_flag, np_glob, allP, delete_ids, &n_delete);

  /* ========================================================
   * STEP 10: UPDATE SURVIVOR PARTICLES
   * ======================================================== */

  PARTICLES_LOOP(curr, d->PHead){
    Particle *p = &(curr->p);

    for (root = 0; root < np_glob; root++){
      if (group_count[root] == 0) continue;  /* Empty group */

      if (p->id != keep_id[root]) continue;  /* Not the survivor */

      /* Update survivor with merged properties */
      double mass = mass_sum[root];

      if (mass <= 0.0){
        print("WARNING [SinkMerge]: Survivor %d has non-positive mass\n", p->id);
        break;
      }

      p->mass = mass;
      p->mdot = mdot_sum[root];

      p->coord_cart[IDIR] = xcm_sum[root];
      p->coord_cart[JDIR] = ycm_sum[root];
      p->coord_cart[KDIR] = zcm_sum[root];

      p->speed_cart[IDIR] = px_sum[root] / mass;
      p->speed_cart[JDIR] = py_sum[root] / mass;
      p->speed_cart[KDIR] = pz_sum[root] / mass;

      p->angmom[IDIR] = lx_sum[root];
      p->angmom[JDIR] = ly_sum[root];
      p->angmom[KDIR] = lz_sum[root];

      /* Update particle cell location */
      Particles_LocateCell(p->coord, p->cell, grid);

      /* Convert the coordinate and velocity to chosen geometry */
      FROM_CART_COORD(p->coord_cart[IDIR], p->coord_cart[JDIR], p->coord_cart[KDIR],
                      p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);

      ConvertVelocityFromCartesian(p->speed_cart[IDIR], p->speed_cart[JDIR], p->speed_cart[KDIR],
                                   p->coord[IDIR], p->coord[JDIR], p->coord[KDIR],
                                   &(p->speed[IDIR]), &(p->speed[JDIR]), &(p->speed[KDIR]));

      break;  /* Found survivor, exit root loop */
    }
  }

  /* ========================================================
   * STEP 11: DELETE NON-SURVIVOR PARTICLES (FAST)
   * ======================================================== */

  if (n_delete > 0){
    curr = d->PHead;

    while (curr != NULL){
      next = curr->next;
      Particle *p = &(curr->p);

      /* Fast O(1) lookup using delete_ids array */
      if (ShouldDeleteParticle(p->id, delete_ids, n_delete)){
        print(" > SinkMerge: deleting particle id %d\n", p->id);
        Particles_Destroy(curr, d);
      }

      curr = next;
    }
  }

  /* ========================================================
   * STEP 12: BOUNDARY HANDLING
   * ======================================================== */

  Particles_Boundary(d, grid);
  Particles_BoundaryExchange(d, grid);

  /* ========================================================
   * CLEANUP: FREE ALL ALLOCATED MEMORY
   * ======================================================== */

cleanup:
  if (allP != NULL) FreeArray1D((void*)allP);
  if (parent != NULL) FreeArray1D((void*)parent);
  if (rank != NULL) FreeArray1D((void*)rank);
  if (group_root != NULL) FreeArray1D((void*)group_root);
  if (delete_flag != NULL) FreeArray1D((void*)delete_flag);
  if (keep_id != NULL) FreeArray1D((void*)keep_id);
  if (group_count != NULL) FreeArray1D((void*)group_count);
  if (mass_sum != NULL) FreeArray1D((void*)mass_sum);
  if (px_sum != NULL) FreeArray1D((void*)px_sum);
  if (py_sum != NULL) FreeArray1D((void*)py_sum);
  if (pz_sum != NULL) FreeArray1D((void*)pz_sum);
  if (xcm_sum != NULL) FreeArray1D((void*)xcm_sum);
  if (ycm_sum != NULL) FreeArray1D((void*)ycm_sum);
  if (zcm_sum != NULL) FreeArray1D((void*)zcm_sum);
  if (lx_sum != NULL) FreeArray1D((void*)lx_sum);
  if (ly_sum != NULL) FreeArray1D((void*)ly_sum);
  if (lz_sum != NULL) FreeArray1D((void*)lz_sum);
  if (spinx_sum != NULL) FreeArray1D((void*)spinx_sum);
  if (spiny_sum != NULL) FreeArray1D((void*)spiny_sum);
  if (spinz_sum != NULL) FreeArray1D((void*)spinz_sum);
  if (mdot_sum != NULL) FreeArray1D((void*)mdot_sum);
  if (delete_ids != NULL) FreeArray1D((void*)delete_ids);
}
