/* ///////////////////////////////////////////////////////////////////// */
/*!
 \ file                                                                    *
 \brief Parallel clump identification using a FellWalker-based algorithm.

 This file contains the implementation of the \c ClumpFind() routine used
 to identify contiguous star-forming gas clouds (clumps) from a scalar
 density field. The algorithm is based on the FellWalker method and is
 designed for distributed-memory parallel simulations.

 Cells with density above a prescribed threshold are grouped into clumps
 by following local density gradients toward nearby maxima. Each walk
 terminates either at a local maximum or by joining an already identified
 structure. The routine also stores all local maxima associated with a
 clump together with the position and value of the global maximum.

 The identified clumps are later used for sink particle seeding and
 sub-grid star formation calculations in cluster-scale sink particle
 models.

 The algorithm proceeds as follows:
 - Cells below the density threshold are excluded.
 - Starting from an unassigned cell, the local density gradient is
 followed iteratively.
 - If a positive gradient exists, the walk moves toward the steepest
 ascent direction.
 - If no local ascent exists, a larger-radius search is performed to
 escape shallow plateaus or noise features.
 - Walks terminating in previously unassigned regions define new clumps.
 - Walks reaching already identified clumps are merged into the existing
 structure.

 To avoid overlap of clump identifiers across MPI ranks, each processor
 applies a rank-dependent offset to its local clump IDs.

 \author A. Mandal (amandal@aip.de)
 \date   March 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
ClumpFindOutput ClumpFind(double ***n, double n_th, int Jump, Grid *grid)
/*!
 * \brief Identify connected density clumps using a FellWalker-like algorithm.
 *
 * This routine detects contiguous overdense structures from a scalar field
 * by performing gradient-ascent walks from all cells above a threshold
 * density. The implementation follows the general philosophy of the
 * FellWalker algorithm, where each valid cell iteratively climbs toward
 * nearby density maxima.
 *
 * Cells with density below \p n_th are excluded from the analysis. For
 * each remaining cell, the algorithm:
 *   - follows the direction of steepest local density increase,
 *   - identifies local density maxima,
 *   - performs a larger-radius search if trapped in a plateau or shallow
 *     extremum,
 *   - and assigns all traversed cells to a clump.
 *
 * If a walk reaches a previously identified clump, the current walk is
 * merged into that clump. Otherwise, a new clump is created.
 *
 * The routine stores:
 *   - all member cells belonging to each clump,
 *   - all detected local maxima,
 *   - and the location/value of the global maximum within the clump.
 *
 * In parallel runs, each MPI rank applies a unique offset to its local
 * clump IDs to avoid overlaps between processors.
 *
 * \param[in]  n       Three-dimensional scalar field used for clump
 *                     identification (typically gas number density).
 * \param[in]  n_th    Threshold density above which cells are considered
 *                     part of a clump.
 * \param[in]  Jump    Search radius used by the large-scale search routine
 *                     when a walk encounters a local plateau or shallow
 *                     maximum.
 * \param[in]  grid    Pointer to the PLUTO grid structure.
 *
 * \return A \c ClumpFindOutput structure containing:
 *         - the total number of identified clumps,
 *         - the clump assignment array,
 *         - and the list of clump structures.
 *
 * \note
 *   The returned assignment array (\c acc) uses:
 *     - \c -1 for cells below threshold or isolated cells,
 *     - \c 0 for unvisited valid cells,
 *     - positive integers for assigned clump IDs.
 *
 * \note
 *   The maximum number of unique clump IDs per MPI rank is assumed to be
 *   smaller than \c NX1*NX2*NX3. Extremely large global grids may require
 *   a different offset strategy to avoid integer overflow.
 *
 * \note
 *   Memory allocated for individual clumps and the returned assignment
 *   array must be released by the caller after use.
 *********************************************************************** */
{
  int i, j, k, i1, j1, k1;
  int walk, offset;
  static int ***added = NULL;
  
  int ***acc   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int);

  if (added == NULL){
    added = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int);
  }

  // create an offset for each proc such that no acc values overlaps 
  // between procs. The maximum number of clumps can be at max the
  // number of cells of the domain, so there is no chance of overlap
  // This will be fine if the global grid size if upto 1024^3.
  // However, if grid size is more than that, the offset values calculated
  // can overshoot the INT_MAX limit. Then you have to find a way.
  // Note that, the actual number of clumps will much less than NX1*NX2*NX3
  // so maybe try reducing the multiplication cator.
  offset = prank*NX1*NX2*NX3;
  
  TOT_LOOP(k,j,i){
    if (n[k][j][i] >= n_th){
      acc[k][j][i] = 0;
          
    }else{
      acc[k][j][i] = -1;
    }
    added[k][j][i] = 0;
  }
  
  int nclump;
  int nn, m;
  
  int    ncell, nlocmax, iglobmax, jglobmax, kglobmax;
  int    ic, jc, kc;
  int    maxindxi, maxindxj, maxindxk;
  double val_globmax;
  double maxgrad, lsearch;
  Cell   grad_info, search_info;
  
  nclump = 0;
  Clump *clumps = (Clump *)malloc(nclump*sizeof(Clump));

  walk = offset;
  
  DOM_LOOP(k,j,i){
    if (acc[k][j][i] < 0) continue;
      
    if (acc[k][j][i] > 0) continue;
      
    if (CheckIsolated(acc,i,j,k)){
      acc[k][j][i] = -1;
      continue;
    }
        
    ncell       = 0;
    nlocmax     = 0; 
    iglobmax    = 0;
    jglobmax    = 0;
    kglobmax    = 0;       
    val_globmax = -1e99;

    INIT_CLUMP(clump);
        
    clump.icell   = (int *)malloc(ncell*sizeof(int));
    clump.jcell   = (int *)malloc(ncell*sizeof(int));
    clump.kcell   = (int *)malloc(ncell*sizeof(int));

    clump.ilocmax = (int *)malloc(nlocmax*sizeof(int));
    clump.jlocmax = (int *)malloc(nlocmax*sizeof(int));
    clump.klocmax = (int *)malloc(nlocmax*sizeof(int));
    clump.val_locmax = (double *)malloc(nlocmax*sizeof(double));
        
    maxgrad = 1e99;
    lsearch = 1e99;
        
    ic = i;
    jc = j;
    kc = k;

    while (lsearch > 0){
      if (acc[kc][jc][ic] == 0){
        if (added[kc][jc][ic] == 0){
          APPEND(clump.icell,ic,ncell,int);
          APPEND(clump.jcell,jc,ncell,int);
          APPEND(clump.kcell,kc,ncell,int);
            
          ncell++;
          added[kc][jc][ic] = 1;
        }
      }else{
        break;
      }
        
      grad_info = GradientCheck(n,grid,ic,jc,kc);
      maxgrad = grad_info.grad;
      maxindxi = grad_info.i;
      maxindxj = grad_info.j;
      maxindxk = grad_info.k;
        
      if (maxgrad>0){
        ic = ic + maxindxi;
        jc = jc + maxindxj;
        kc = kc + maxindxk;
          
        if (acc[kc][jc][ic] == 0){
          if (added[kc][jc][ic] == 0){
          
            APPEND(clump.icell,ic,ncell,int);
            APPEND(clump.jcell,jc,ncell,int);
            APPEND(clump.kcell,kc,ncell,int);
                
            ncell++;
            added[kc][jc][ic] = 1;
          }
        }else{
          break;
        }
      }else if (maxgrad <= 0){
        
        APPEND(clump.ilocmax,ic,nlocmax,int);
        APPEND(clump.jlocmax,jc,nlocmax,int);
        APPEND(clump.klocmax,kc,nlocmax,int);
        APPEND(clump.val_locmax,n[kc][jc][ic],nlocmax,double)
        
        nlocmax++;
            
        if (n[kc][jc][ic] > val_globmax){
          val_globmax = n[kc][jc][ic];
          iglobmax = ic;
          jglobmax = jc;
          kglobmax = kc;           
        }
          
        search_info = LargeSearch(n,grid,ic,jc,kc,Jump);
        lsearch  = search_info.grad;
        ic = ic + search_info.i;
        jc = jc + search_info.j;
        kc = kc + search_info.k;
      }
    }  
    if (acc[kc][jc][ic] == 0){
      walk += 1;
         
      for (nn=0; nn<ncell; nn++){
        acc[clump.kcell[nn]][clump.jcell[nn]][clump.icell[nn]] = walk;
      }
          
      clump.acc   = walk;
      clump.ncell = ncell;
      clump.nlocmax = nlocmax;
      clump.iglobmax = iglobmax;
      clump.jglobmax = jglobmax;
      clump.kglobmax = kglobmax;
      clump.val_globmax = val_globmax;
          
      APPEND(clumps,clump,nclump,Clump);
      nclump++;
    }else{ /* if walk join to a previously assigned clump */
      for (nn=0; nn<ncell; nn++){
        acc[clump.kcell[nn]][clump.jcell[nn]][clump.icell[nn]] = acc[kc][jc][ic];
      }
      for (m=0; m<nclump; m++){
        if (clumps[m].acc == acc[kc][jc][ic]){
            
          /*extend the arrays in the existing clumps */
          clumps[m].icell = realloc(clumps[m].icell,(clumps[m].ncell+ncell)*sizeof(int));
          clumps[m].jcell = realloc(clumps[m].jcell,(clumps[m].ncell+ncell)*sizeof(int));
          clumps[m].kcell = realloc(clumps[m].kcell,(clumps[m].ncell+ncell)*sizeof(int));
            
          /*copy the values to existing clump arrays */
          memcpy(clumps[m].icell + clumps[m].ncell, clump.icell, ncell*sizeof(int));
          memcpy(clumps[m].jcell + clumps[m].ncell, clump.jcell, ncell*sizeof(int));
          memcpy(clumps[m].kcell + clumps[m].ncell, clump.kcell, ncell*sizeof(int));
            
          clumps[m].ncell += ncell;
            
          /*similar to the previous */
          clumps[m].ilocmax = realloc(clumps[m].ilocmax, (clumps[m].nlocmax + nlocmax)*sizeof(int));
          clumps[m].jlocmax = realloc(clumps[m].jlocmax, (clumps[m].nlocmax + nlocmax)*sizeof(int));
          clumps[m].klocmax = realloc(clumps[m].klocmax, (clumps[m].nlocmax + nlocmax)*sizeof(int));
          clumps[m].val_locmax = realloc(clumps[m].val_locmax, (clumps[m].nlocmax + nlocmax)*sizeof(double));
            
          memcpy(clumps[m].ilocmax + clumps[m].nlocmax, clump.ilocmax, nlocmax*sizeof(int));
          memcpy(clumps[m].jlocmax + clumps[m].nlocmax, clump.jlocmax, nlocmax*sizeof(int));
          memcpy(clumps[m].klocmax + clumps[m].nlocmax, clump.klocmax, nlocmax*sizeof(int));
          memcpy(clumps[m].val_locmax + clumps[m].nlocmax, clump.val_locmax, nlocmax*sizeof(double));
            
          clumps[m].nlocmax += nlocmax;
              
          if (val_globmax >= clumps[m].val_globmax){
            clumps[m].val_globmax = val_globmax;
            clumps[m].iglobmax = iglobmax;
            clumps[m].jglobmax = jglobmax;
            clumps[m].kglobmax = kglobmax;
          }
          FreeClumpInfo(&clump);
          break;
        }
      }
    }/* end if acc[kc][jc][ic] != 0*/
  }/* end of DOM_LOOP */
  
  ClumpFindOutput info = {.nclump = nclump, .acc = acc, .clumps = clumps};
  return info;
}
