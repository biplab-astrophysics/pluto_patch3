#include "pluto.h"

ClumpFindOutput ClumpFind(double ***n, double n_th, int Jump, Grid *grid)
{
  int i, j, k, i1, j1, k1;
  int walk, offset;
  
  int ***acc   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int);
  int ***added = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, int);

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
  
  FreeArray3D((void ***) added);
  
  ClumpFindOutput info = {.nclump = nclump, .acc = acc, .clumps = clumps};
  return info;
}
