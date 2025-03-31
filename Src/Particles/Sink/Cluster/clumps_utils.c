#include "pluto.h"

#define UNIT_TIME  ((UNIT_LENGTH)/(UNIT_VELOCITY))

// compare function for qsort
int compare(const void *a, const void *b){
  return (*(int *)a - *(int *)b);
}

/* argsort routine */
int compareElements(const void *a, const void *b)
{
  return ((Element *)b)->value - ((Element *)a)->value;
}

int *argsort(double *arr, int size)
{
  int i;
  
  Element *elements = ARRAY_1D(size,Element);
  for (i=0; i<size; i++){
    elements[i].value = arr[i];
    elements[i].index = i;
  }
  
  qsort(elements,size,sizeof(Element),compareElements);
  
  int *sortedIndices = ARRAY_1D(size,int);
  for (i=0; i<size; i++){
    sortedIndices[i] = elements[i].index;
  }
  
  FreeArray1D((void *)elements);
  
  return sortedIndices;
  
}

// Free the data of a particluar clump
void FreeClumpInfo(Clump *clump)
{
  if (clump->icell != NULL)       free(clump->icell); clump->icell = NULL;
  if (clump->jcell != NULL)       free(clump->jcell); clump->jcell = NULL;
  if (clump->kcell != NULL)       free(clump->kcell); clump->kcell = NULL;
  if (clump->ilocmax != NULL)     free(clump->ilocmax); clump->ilocmax = NULL;
  if (clump->jlocmax != NULL)     free(clump->jlocmax); clump->jlocmax = NULL;
  if (clump->klocmax != NULL)     free(clump->klocmax); clump->klocmax = NULL;
  if (clump->val_locmax != NULL)  free(clump->val_locmax); clump->val_locmax = NULL;
  if (clump->sink_id != NULL)     free(clump->sink_id); clump->sink_id = NULL;
  if (clump->acc_neib != NULL)    free(clump->acc_neib); clump->acc_neib = NULL;
  if (clump->saddle_neib != NULL) free(clump->saddle_neib); clump->saddle_neib = NULL;
}

// Free Clumps array
void FreeClumpsData(Clump *clumps, int nclump)
{
  int ic;
  for (ic=0; ic<nclump; ic++){
    FreeClumpInfo(&clumps[ic]);
  }
  
  free(clumps);
  clumps = NULL;
}

// Gradient check function
Cell GradientCheck(double ***d, Grid *grid, int i, int j, int k)
{
  int ii, jj, kk, k1, j1, i1;
  
  int maxindxi = 0;
  int maxindxj = 0;
  int maxindxk = 0;
  
  double maxgrad = -1e99;
  double g;
  
  for (k1=-1; k1<=1; k1++){
    for (j1=-1; j1<=1; j1++){
      for (i1=-1; i1<=1; i1++){
        ii = i + i1;
        jj = j + j1;
        kk = k + k1;
        
        if (ii != i || jj != j || kk != k){
          g = (d[kk][jj][ii] - d[k][j][i])/sqrt(i1*i1 + j1*j1 + k1*k1);
          
          if (g > maxgrad){
            maxgrad = g;
            maxindxi = i1;
            maxindxj = j1;
            maxindxk = k1;
          }
        }
      }
    }
  }
  
  Cell info = {.i = maxindxi, .j = maxindxj, .k = maxindxk, .grad = maxgrad};
  return info;
}

//Large search function

Cell LargeSearch(double ***d, Grid *grid, int i, int j, int k, int Jump)
{ 
  int ibeg = MAX(i-Jump, 0);
  int jbeg = MAX(j-Jump, 0);
  int kbeg = MAX(k-Jump, 0);
  
  int iend = MIN(i+Jump,NX1_TOT-1);
  int jend = MIN(j+Jump,NX2_TOT-1);
  int kend = MIN(k+Jump,NX3_TOT-1);
  
  int ii, jj, kk;
  
  double maxgrad = -1e99;
  int maxindxi = 0;
  int maxindxj = 0;
  int maxindxk = 0;
  
  double g;
  
  for (kk=kbeg; kk<=kend; kk++){
    for (jj=jbeg; jj<=jend; jj++){
      for (ii=ibeg; ii<=iend; ii++){
      
        if (ii != i || jj!=j || kk != k){
          g = (d[kk][jj][ii] - d[k][j][i]);
          
          if (g > maxgrad){
            maxgrad = g;
            maxindxi = ii;
            maxindxj = jj;
            maxindxk = kk;
          }
        }
      }
    }
  }
  
  Cell info = {.i = maxindxi - i, .j = maxindxj - j, .k = maxindxk - k, .grad = maxgrad};
  return info;
}

// check if the pixel if isolated
int CheckIsolated(int ***acc, int i, int j, int k)
{
  int i1, j1, k1;
  int ii, jj, kk;
  
  int isolated = 1;
  
  for (k1=-1; k1<=1; k1++){
    for (j1=-1; j1<=1; j1++){
      for (i1=-1; i1<=1; i1++){
        ii = i1 + i;
        jj = j1 + j;
        kk = k1 + k;
            
        if (ii!=i || jj!=j || kk != k){
          if (acc[kk][jj][ii] >=0 ){
            return 0;
          }
        }
      }
    }
  }
  return isolated;
}


// check if an element exist in an array
int In(int b, int *a, int n)
{
  int i;
  int in = NO;
  for (i=0; i<n; i++){
    if (b == a[i]){
      in = YES;
      break;
    }
  }
  return in;
}

// check if the given pixel is a boundary pixel
BoundaryStruct CheckBoundary(int ***acc, int i, int j, int k)
{
  int i1, j1, k1, ii, jj, kk, m;
  int isboundary = NO;
  int nbound = 0;
  
  BoundaryStruct info;
  info.acc_bound = (int *)malloc(nbound*sizeof(int));
  info.n_per_bound = (int *)malloc(nbound*sizeof(int));
  
  for (k1=-1; k1<=1; k1++){
    for (j1=-1; j1<=1; j1++){
      for (i1=-1; i1<=1; i1++){
        ii = i + i1;
        jj = j + j1;
        kk = k + k1;
        
        if (acc[kk][jj][ii] != acc[k][j][i] && acc[kk][jj][ii] != -1){
          isboundary = YES;
          if (!In(acc[kk][jj][ii],info.acc_bound,nbound)){
            APPEND(info.acc_bound, acc[kk][jj][ii], nbound, int);
            APPEND(info.n_per_bound, 1, nbound, int);
            nbound ++;
          }else{
            for (m=0; m<nbound; m++){
              if (info.acc_bound[m] == acc[kk][jj][ii]){
                info.n_per_bound[m] += 1;
              }
            }
          }
        }
      }
    }
  }

  info.nbound     = nbound;
  info.isboundary = isboundary;

  return info;
}

// Find neighbour of each clump
void FindNeighbors(Clump *clumps, int nclump, int ***acc, double ***data, Grid *grid)
{
  int m, n, p, q;
  int ncell, *icell, *jcell, *kcell;
  int *acc_neib, *ncell_neib, *new_acc_neib;
  double bmax, *saddle_neib, *new_saddle_neib;
  int n_neib, new_n_neib;
  
  BoundaryStruct bound;
  
  for (m=0; m<nclump; m++){
    ncell = clumps[m].ncell;
    
    icell = clumps[m].icell;
    jcell = clumps[m].jcell;
    kcell = clumps[m].kcell;
    
    n_neib = 0;
    bmax   = -1.e99;
    
    acc_neib = (int *)malloc(n_neib*sizeof(int)); /* to store all the neighbour acc to this clump*/
    saddle_neib = (double *)malloc(n_neib*sizeof(double)); /*to store the corresponding maximum saddle value*/
    ncell_neib = (int *)malloc(n_neib*sizeof(int));
    
    for (n=0; n<ncell; n++){
      bound = CheckBoundary(acc, icell[n], jcell[n], kcell[n]);
      
      /* if this cell is not boundary skip to the next cell */
      if (!bound.isboundary){
        //free boundary struct first
        free(bound.acc_bound);
        bound.acc_bound = NULL;
        free(bound.n_per_bound);
        bound.n_per_bound = NULL;
        continue;
      }
      /* loop over the neibouring clumps acc for this cell */
      for (p=0; p<bound.nbound; p++){
        bmax = data[kcell[n]][jcell[n]][icell[n]];
        
        /* if this acc is not added to the neighbor list of this clump*/  
        if (!In(bound.acc_bound[p], acc_neib, n_neib)){
        
          APPEND(acc_neib,bound.acc_bound[p],n_neib,int);
          APPEND(saddle_neib,bmax,n_neib,double);
          APPEND(ncell_neib,bound.n_per_bound[p],n_neib,int);
          n_neib += 1;
          
        }else{/* if already added, check is the saddle value if higher for this cell */
          for (q=0; q<n_neib; q++){
            if (bound.acc_bound[p] == acc_neib[q]){
              saddle_neib[q] = MAX(bmax,saddle_neib[q]);
              ncell_neib[q] += bound.n_per_bound[p];
            }
          }
        }
      }
      //free boundary struct
      free(bound.acc_bound);
      bound.acc_bound = NULL;
      free(bound.n_per_bound);
      bound.n_per_bound = NULL;
    }
    
    new_n_neib = 0;
    new_acc_neib = (int *)malloc(new_n_neib*sizeof(int));
    new_saddle_neib = (double *)malloc(new_n_neib*sizeof(double));
    
    for (p=0; p<n_neib; p++){
      if (ncell_neib[p] > 1){
        APPEND(new_acc_neib,acc_neib[p],new_n_neib,int);
        APPEND(new_saddle_neib,saddle_neib[p],new_n_neib,double);
        new_n_neib += 1;
      }
    }
    
    free(acc_neib); acc_neib = NULL;
    free(saddle_neib); saddle_neib = NULL;
    free(ncell_neib); ncell_neib = NULL;
    
    clumps[m].n_neib = new_n_neib;
    clumps[m].acc_neib = new_acc_neib;
    clumps[m].saddle_neib = new_saddle_neib;
  }
}

// check which of the neighbouring clumps will be merged depending of the peak_fraction and peak_to_saddle ratio
MergeStruct *FindClumpsToMerge(Clump *clumps, int nclump, Grid *grid)
{
  int    i, n, nb;
  int    n_neib;
  int    *acc_neib;
  double *saddle_neib;
  int    *acc_neib_to_merge;
  int    n_neib_to_merge;
  int    index;
  
  double saddle_this, max_neib, max_this, peak_frac, peak_to_saddle;  
  
  HashTable hashTable;
  InitializeHashTable(&hashTable,nclump);
  
  for (n=0; n<nclump; n++){
    HashInsert(&hashTable,clumps[n].acc,n);
  }

  int nelement = 0;
  MergeStruct *merge_list = (MergeStruct *)malloc(nclump*sizeof(MergeStruct));
  
  for (n=0; n<nclump; n++){
    n_neib = clumps[n].n_neib;
    acc_neib = clumps[n].acc_neib;
    saddle_neib = clumps[n].saddle_neib;
    max_this = clumps[n].val_globmax;
    
    n_neib_to_merge = 0;
    acc_neib_to_merge = (int*)malloc(n_neib_to_merge*sizeof(int));
    
    for (nb=0; nb<n_neib; nb++){
      index = HashSearch(&hashTable,acc_neib[nb]); //search index for this acc value
 
      max_neib = clumps[index].val_globmax;

      saddle_this = saddle_neib[nb];
          
      if (saddle_this > 1000.){
        APPEND(acc_neib_to_merge,acc_neib[nb],n_neib_to_merge,int);
        n_neib_to_merge += 1;
      }else{
        if (max_neib > max_this){
          peak_frac = max_this/max_neib;
          peak_to_saddle = saddle_this/max_this;
        }else{
          peak_frac = max_neib/max_this;
          peak_to_saddle = saddle_this/max_neib;
        }
            
        if ((peak_frac < 0.5 && peak_to_saddle > 0.7) || (peak_frac>0.8 && peak_to_saddle>0.8)){
          APPEND(acc_neib_to_merge,acc_neib[nb],n_neib_to_merge,int);
          n_neib_to_merge += 1;
        }
      }
    }//end of neibour loops

    merge_list[n].acc = clumps[n].acc;
    merge_list[n].n_neib = n_neib_to_merge;
    merge_list[n].acc_neib = acc_neib_to_merge;
  }//end of first clumps loop 
  
  FreeHashTable(&hashTable);
  
  return merge_list;
}

// Depth First Search (DFS) algorithm
void DFS(int node, MergeStruct *merge_list, int *visited, GroupInfo *group, HashTable *hashTable, Grid *grid)
{
  int n_neib, i, j;
  int *acc_neib;
  int index;
  
  index = HashSearch(hashTable,node);
  
  if (visited[index]) return;

  visited[index] = 1;

  APPEND(group->acc,node,group->nmember,int);  
  group->nmember += 1;
  
  n_neib = merge_list[index].n_neib;
  acc_neib = merge_list[index].acc_neib;
  
  if (n_neib != 0){
    for (i=0; i<n_neib; i++){
      DFS(acc_neib[i],merge_list,visited,group,hashTable, grid);
    }
  }
}

// Function to group all the clumps that will be merged to single clump
GroupOutput GroupNeighbors(MergeStruct *merge_list, int nelements, Grid *grid)
{
  int node, i, j, index;
  int *visited = (int*)malloc(nelements*sizeof(int));
  int ngroup = 0;
  
  HashTable hashTable;
  InitializeHashTable(&hashTable,nelements);

  for (i=0; i<nelements; i++){
    HashInsert(&hashTable,merge_list[i].acc,i);
    visited[i] = 0;
  }
  
  GroupInfo *groups = (GroupInfo*)malloc(nelements*sizeof(GroupInfo));

  for (i=0; i<nelements; i++){
    node = merge_list[i].acc;
    index = i;
    
    if (!visited[index]){
      GroupInfo group;;
      group.nmember = 0;
      group.acc = (int*)malloc(group.nmember*sizeof(int));
      
      DFS(node, merge_list, visited, &group, &hashTable, grid);
      
      groups[ngroup].id = ngroup+1;
      groups[ngroup].nmember = group.nmember;
      groups[ngroup].acc = group.acc;
      ngroup += 1;
    }
  }

  free(visited);
  visited = NULL;
  FreeHashTable(&hashTable);
  
  groups = realloc(groups,ngroup*sizeof(GroupInfo));
  
  GroupOutput info = {.ngroup=ngroup, .groups = groups};
  return info;
}

void FreeGroups(GroupInfo *groups, int ngroup)
{
  int i;
  for (i=0; i<ngroup; i++){
    free(groups[i].acc);
    groups[i].acc = NULL;
  }
  free(groups);
  groups = NULL;
}

// Function to merge all the clumps in a group

Clump *MergeClumpGroups(Clump *clumps, int *nclump1, GroupInfo *groups, int ngroup, double ***rho, Grid *grid)
{
  int i, j, k, m, n, idx;
  int ncell, nlocmax, nmember;
  int nclump = *nclump1;
  
  int nclump_new = 0;
  Clump *new_clumps = (Clump*)malloc(nclump_new*sizeof(Clump));
  
  HashTable hashTable;
  
  InitializeHashTable(&hashTable,nclump);
  int key_min = INT_MAX;
  int key_max = INT_MIN;
  
  for (m=0; m<nclump; m++){
    HashInsert(&hashTable,clumps[m].acc,m);
    key_min = MIN(key_min,clumps[m].acc);
    key_max = MAX(key_max,clumps[m].acc);
  }
  hashTable.key_min = key_min;
  hashTable.key_max = key_max;

  int offset, count;

  #ifdef PARALLEL
  int dn = ngroup;
  int *dn_arr = ARRAY_1D(g_nprocs,int);
  MPI_Allgather(&dn,1,MPI_INT,dn_arr,1,MPI_INT,MPI_COMM_WORLD);
  
  offset = 1;
  for (i=0; i<prank; i++){
    offset += dn_arr[i];
  }
  count = offset;
  #else
  count = 1;
  #endif
  
  for (n=0; n<ngroup; n++){
    // initialize a new clump structure to store the merged values
    INIT_CLUMP(new_clump);
  
    ncell = 0;
    nlocmax = 0;
    new_clump.ncell = ncell;
    new_clump.icell = (int*)malloc(ncell*sizeof(int));
    new_clump.jcell = (int*)malloc(ncell*sizeof(int));
    new_clump.kcell = (int*)malloc(ncell*sizeof(int));
    new_clump.nlocmax = nlocmax;
    new_clump.ilocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.jlocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.klocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.val_locmax = (double*)malloc(nlocmax*sizeof(double));
    new_clump.val_globmax = -1e99;

    for (m=0; m<groups[n].nmember; m++){
      //search index of the member_acc in local clumps array
      idx = HashSearch(&hashTable,groups[n].acc[m]);
      
      if (idx != -1){
        ncell += clumps[idx].ncell;
        new_clump.icell = realloc(new_clump.icell,ncell*sizeof(int));
        new_clump.jcell = realloc(new_clump.jcell,ncell*sizeof(int));
        new_clump.kcell = realloc(new_clump.kcell,ncell*sizeof(int));
        
        memcpy(new_clump.icell+new_clump.ncell,clumps[idx].icell,sizeof(int)*clumps[idx].ncell);
        memcpy(new_clump.jcell+new_clump.ncell,clumps[idx].jcell,sizeof(int)*clumps[idx].ncell);
        memcpy(new_clump.kcell+new_clump.ncell,clumps[idx].kcell,sizeof(int)*clumps[idx].ncell);
        new_clump.ncell = ncell;
        
        nlocmax += clumps[idx].nlocmax;
        new_clump.ilocmax    = realloc(new_clump.ilocmax,nlocmax*sizeof(int));
        new_clump.jlocmax    = realloc(new_clump.jlocmax,nlocmax*sizeof(int));
        new_clump.klocmax    = realloc(new_clump.klocmax,nlocmax*sizeof(int));
        new_clump.val_locmax = realloc(new_clump.val_locmax,nlocmax*sizeof(double));
        
        memcpy(new_clump.ilocmax+new_clump.nlocmax,clumps[idx].ilocmax,sizeof(int)*clumps[idx].nlocmax);
        memcpy(new_clump.jlocmax+new_clump.nlocmax,clumps[idx].jlocmax,sizeof(int)*clumps[idx].nlocmax);
        memcpy(new_clump.klocmax+new_clump.nlocmax,clumps[idx].klocmax,sizeof(int)*clumps[idx].nlocmax);
        memcpy(new_clump.val_locmax+new_clump.nlocmax,clumps[idx].val_locmax,sizeof(double)*clumps[idx].nlocmax);
        new_clump.nlocmax = nlocmax;
        
        if (new_clump.val_globmax < clumps[idx].val_globmax){
          new_clump.val_globmax = clumps[idx].val_globmax;
          new_clump.iglobmax = clumps[idx].iglobmax;
          new_clump.jglobmax = clumps[idx].jglobmax;
          new_clump.kglobmax = clumps[idx].kglobmax;
        }
      }
    }

    new_clump.id = count;
    count++;
    
    new_clump.shared = NO;
    #ifdef PARALLEL
      APPEND(new_clumps, new_clump, nclump_new, Clump);
      nclump_new += 1;
    #else  
    if (new_clump.ncell > CLUMP_MIN_CELL){
      double rho_sum = 0;
      for (n=0; n<new_clump.ncell; n++){
        i = new_clump.icell[n];
        j = new_clump.jcell[n];
        k = new_clump.kcell[n];
        
        rho_sum += rho[k][j][i];
      }
      
      new_clump.mean_dens = rho_sum/new_clump.ncell;
      
      APPEND(new_clumps, new_clump, nclump_new, Clump);
      nclump_new += 1;
    }else{
      FreeClumpInfo(&new_clump);
    } 
    #endif
  }
  
  // Free old clump data 
  FreeClumpsData(clumps,nclump);

  #ifdef PARALLEL
  FreeArray1D((void *) dn_arr);
  #endif

  FreeHashTable(&hashTable);
  *nclump1 = nclump_new;
  
  return new_clumps;
}

void AssignACC(Clump *clumps, int nclump, int ***acc, Grid *grid)
{
  int ic, n, ncell;
  int *icell, *jcell, *kcell;
  
  for (ic=0; ic<nclump; ic++){
    ncell = clumps[ic].ncell;
    icell = clumps[ic].icell;
    jcell = clumps[ic].jcell;
    kcell = clumps[ic].kcell;
    
    for (n=0; n<ncell; n++){
      acc[kcell[n]][jcell[n]][icell[n]] = clumps[ic].id;
    }
  }
}

void CopyClumpInfo(Clump *dest, const Clump *src)
{
  dest->id          = src->id;
  dest->acc         = src->acc; 
  dest->ncell       = src->ncell;
  dest->nlocmax     = src->nlocmax;
  dest->iglobmax    = src->iglobmax;
  dest->jglobmax    = src->jglobmax;
  dest->kglobmax    = src->kglobmax;
  dest->val_globmax = src->val_globmax;
  dest->shared      = src->shared;
  
  dest->icell       = (int*)malloc(src->ncell*sizeof(int));
  dest->jcell       = (int*)malloc(src->ncell*sizeof(int));
  dest->kcell       = (int*)malloc(src->ncell*sizeof(int));

  dest->ilocmax     = (int*)malloc(src->nlocmax*sizeof(int));
  dest->jlocmax     = (int*)malloc(src->nlocmax*sizeof(int));
  dest->klocmax     = (int*)malloc(src->nlocmax*sizeof(int));
  dest->val_locmax  = (double*)malloc(src->nlocmax*sizeof(double));
  
  memcpy(dest->icell, src->icell, src->ncell*sizeof(int));
  memcpy(dest->jcell, src->jcell, src->ncell*sizeof(int));
  memcpy(dest->kcell, src->kcell, src->ncell*sizeof(int));
  
  memcpy(dest->ilocmax, src->ilocmax, src->nlocmax*sizeof(int));
  memcpy(dest->jlocmax, src->jlocmax, src->nlocmax*sizeof(int));
  memcpy(dest->klocmax, src->klocmax, src->nlocmax*sizeof(int));
  memcpy(dest->val_locmax, src->val_locmax, src->nlocmax*sizeof(double));
  
  dest->sink_id = NULL;
  dest->acc_neib = NULL;
  dest->saddle_neib = NULL;
}


void ReorderClumps(Data *d, Clump *clumps, int nclump)
{
  int i, j;
  int *idx, *ilocmax, *jlocmax, *klocmax, nlocmax;
  double *val_locmax, mean_dens;
  
  for (i=0; i<nclump; i++){
    nlocmax = clumps[i].nlocmax;
    
    // sort the local max in decending order
    idx = argsort(clumps[i].val_locmax,nlocmax);
    
    ilocmax = ARRAY_1D(nlocmax,int);
    jlocmax = ARRAY_1D(nlocmax,int);
    klocmax = ARRAY_1D(nlocmax,int);
    val_locmax = ARRAY_1D(nlocmax,double);

    // copy the cell values to temporary arrays
    // that will be modified according to the sorting    
    memcpy(ilocmax,clumps[i].ilocmax,nlocmax*sizeof(int));
    memcpy(jlocmax,clumps[i].jlocmax,nlocmax*sizeof(int));
    memcpy(klocmax,clumps[i].klocmax,nlocmax*sizeof(int));
    memcpy(val_locmax,clumps[i].val_locmax,nlocmax*sizeof(double));
    
    // update the cell values in soring orders
    for (j=0; j<nlocmax; j++){
      clumps[i].ilocmax[j] = ilocmax[idx[j]];
      clumps[i].jlocmax[j] = jlocmax[idx[j]];
      clumps[i].klocmax[j] = klocmax[idx[j]];
      clumps[i].val_locmax[j] = val_locmax[idx[j]];
    }
    
    FreeArray1D((void *) idx);
    FreeArray1D((void *) ilocmax);  
    FreeArray1D((void *) jlocmax);
    FreeArray1D((void *) klocmax);
    FreeArray1D((void *) val_locmax);
  }
}



void CalculateSFRClump(Data *d, Clump *clumps, int index, Grid *grid)
{
  int ncell, n;
  int *icell, *jcell, *kcell;
  int i, j, k;

  int this_id, tot_cell;
  double mass, vxcm, vycm, vzcm, vol, cs_rms, max_gpot, sqrt_rho, mean_dens, temp, prs_mag, prs_therm, beta, mean_beta, rms_beta; 
  double m, egrav, sigmavx, sigmavy, sigmavz;
  double sigmav, ekin, alpha, Mach, s_crit, sigma_s, SFRff, tff0, SFR, tot_mass;
  
  double ***rho, ***vx, ***vy, ***vz, ***prs, ***gpot;
  double ***dV = grid->dV;
  
  rho  = d->Vc[RHO];
  vx   = d->Vc[VX1];
  vy   = d->Vc[VX2];
  vz   = d->Vc[VX3];
  gpot = d->Gpot;
  #if EOS != ISOTHERMAL
  prs  = d->Vc[PRS];
  #endif
    
  icell = clumps[index].icell;
  jcell = clumps[index].jcell;
  kcell = clumps[index].kcell;
      
  ncell = clumps[index].ncell;
  
  mass = 0.;
  vxcm = 0.;
  vycm = 0.;
  vzcm = 0.;
    
  vol = 0.;
  cs_rms = 0.;
  max_gpot = -1e99;
  tot_cell = 0;
  sqrt_rho = 0.;
  
  mean_beta = 0.;
  rms_beta = 0.;
      
  for (n=0; n<ncell; n++){
    i = icell[n];
    j = jcell[n];
    k = kcell[n];
    
    #if EOS != ISOTHERMAL
    temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
    #else
    temp = POW2(g_isoSoundSpeed)*KELVIN;
    #endif
    
    if (temp > SFR_TEMP_THRESH) continue;
    
    tot_cell += 1;
        
    vol += dV[k][j][i];
    m = rho[k][j][i]*dV[k][j][i];
        
    sqrt_rho += sqrt(rho[k][j][i]);
        
    mass += m;
    vxcm += m*vx[k][j][i];
    vycm += m*vy[k][j][i];
    vzcm += m*vz[k][j][i];
    
    #if EOS != ISOTHERMAL    
    cs_rms += m*g_gamma*prs[k][j][i]/rho[k][j][i];
    #else
    cs_rms += m*POW2(g_isoSoundSpeed);
    #endif
    
    max_gpot = MAX(max_gpot,gpot[k][j][i]);
    
    /* In magnetic field is present calculate mean plasma beta */
    #if (PHYSICS == MHD || PHYSICS == RMHD)
    prs_mag = POW2(d->Vc[BX1][k][j][i]) +
              POW2(d->Vc[BX2][k][j][i]) +
              POW2(d->Vc[BX3][k][j][i]);
    prs_mag = prs_mag/(8.*CONST_PI);
    
    #if EOS != ISOTHERMAL
    prs_therm = prs[k][j][i];
    #else
    prs_therm = rho[k][j][i]*POW2(g_isoSoundSpeed);
    #endif
    
    beta = prs_therm/prs_mag;
    
    mean_beta += m*beta;
    rms_beta += m*POW2(beta);
    #endif
  }
  
  if (tot_cell < CLUMP_MIN_CELL){
    clumps[index].SFR = 0.;
    return;
  }
  
  vxcm = vxcm/mass;
  vycm = vycm/mass;
  vzcm = vzcm/mass;
    
  mean_dens = mass/vol;
  cs_rms = sqrt(cs_rms/mass);
  
  mean_beta = mean_beta/mass;
  rms_beta  = sqrt(rms_beta/mass);
    
  egrav   = 0.;
  sigmavx = 0.;
  sigmavy = 0.;
  sigmavz = 0.;
  
  for (n=0; n<ncell; n++){
    i = icell[n];
    j = jcell[n];
    k = kcell[n];

    #if EOS != ISOTHERMAL
    temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
    #else
    temp = POW2(g_isoSoundSpeed)*KELVIN;
    #endif
    
    if (temp > SFR_TEMP_THRESH) continue;
        
    m = rho[k][j][i]*dV[k][j][i];
        
    sigmavx += m*POW2(vx[k][j][i]-vxcm);
    sigmavy += m*POW2(vy[k][j][i]-vycm);
    sigmavz += m*POW2(vz[k][j][i]-vzcm);
        
    egrav += REDUCED_G*m*(gpot[k][j][i] - max_gpot);
  }

  sigmavx = sqrt(sigmavx/mass);
  sigmavy = sqrt(sigmavy/mass);
  sigmavz = sqrt(sigmavz/mass);
    
  sigmav = sqrt(POW2(sigmavx) + POW2(sigmavy) + POW2(sigmavz));
  ekin = 0.5*mass*POW2(sigmav);
  alpha = 2.*ekin/fabs(egrav);
  Mach = sigmav/cs_rms;
  
  double beta_coeff = 1./(1.+(1./mean_beta));
  
  #if (PHYSICS == HD || PHYSICS == RHD)  
  s_crit = log(POW2(CONST_PI*phi_x*Mach)*alpha/5.);
  sigma_s = sqrt(log(1.+POW2(b_turb*Mach)));
  #elif (PHYSICS == MHD || PHYSICS == RMHD)
  s_crit = log(POW2(CONST_PI*phi_x*Mach)*alpha*beta_coeff/5.);
  sigma_s = sqrt(log(1.+POW2(b_turb*Mach)*beta_coeff));
  #endif
    
  SFRff = (0.5*epsilon_SFR/phi_t)*exp(3.*POW2(sigma_s)/8.)*(1.+erf((POW2(sigma_s)-s_crit)/sqrt(2*POW2(sigma_s))));
    
  tff0 = sqrt(3.*CONST_PI/(32.*CONST_G*mean_dens*UNIT_DENSITY))/UNIT_TIME;
    
  SFR = SFRff*mass/tff0;  
  tot_mass = SFR*g_dt;
  
  clumps[index].SFR = SFR;
  clumps[index].alpha = alpha;
  clumps[index].sigmav = sigmav;
  clumps[index].Mach = Mach;  

  for (n=0; n<ncell; n++){
    i = icell[n];
    j = jcell[n];
    k = kcell[n];

    #if EOS != ISOTHERMAL
    temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
    #else
    temp = POW2(g_isoSoundSpeed)*KELVIN;
    #endif
    
    if (temp > SFR_TEMP_THRESH) continue;
    
    d->deltaM[k][j][i] = (sqrt(rho[k][j][i])/sqrt_rho)*tot_mass;
  }
}



void CalculateSFR(Data *d, Clump *clumps, int nclump, Grid *grid)
{
  int ic, ic1, ic2, cid, idx, n;
  
  double beg_time, end_time, tot_time;
  
  // Reset the deltaM array to store the values at this step
  ResetArray3D(d->deltaM,NX1_TOT,NX2_TOT,NX3_TOT,double);
  
  // Calculate the SFR of non-shared clumps
  for (ic=0; ic<nclump; ic++){
    if (clumps[ic].shared == NO){
      CalculateSFRClump(d,clumps,ic,grid);
    }
  }
  
  #ifdef PARALLEL
  // If the program runs in parallel then only we have shared clumps
  // So proceed to the following part
  
  MPI_Barrier(MPI_COMM_WORLD);

  int ncell;
  int *icell, *jcell, *kcell;
  int i, j, k;
  
  int this_id, tot_cell;
  double mass, vxcm, vycm, vzcm, vol, cs_rms, max_gpot, sqrt_rho, mean_dens, temp, beta, mean_beta, rms_beta, prs_mag, prs_therm; 
  double m, egrav, sigmavx, sigmavy, sigmavz;
  double sigmav, ekin, alpha, Mach, s_crit, sigma_s, SFRff, tff0, SFR, tot_mass;

  double ***rho, ***vx, ***vy, ***vz, ***prs, ***gpot;
  double ***dV = grid->dV;
  
  
  rho  = d->Vc[RHO];
  vx   = d->Vc[VX1];
  vy   = d->Vc[VX2];
  vz   = d->Vc[VX3];
  gpot = d->Gpot;
  
  #if EOS != ISOTHERMAL  
  prs  = d->Vc[PRS];
  #endif
  
  HashTable hashTable;

  InitializeHashTable(&hashTable, nclump);
  
  int key_min = INT_MAX;
  int key_max = INT_MIN;
  
  for (ic=0; ic<nclump; ic++){
    HashInsert(&hashTable,clumps[ic].id,ic);
    key_min = MIN(key_min,clumps[ic].id);
    key_max = MAX(key_max,clumps[ic].id);
  }
  
  hashTable.key_min = key_min;
  hashTable.key_max = key_max;
  
  // create a global list of unique shared clumps id
  int nshared;
  int *shared_ids = GatherSharedClumpsID(clumps, nclump, &nshared, grid);
  
  for (ic1=0; ic1<nshared; ic1++){
    
    cid = shared_ids[ic1];
    
    mass = 0.;
    vxcm = 0.;
    vycm = 0.;
    vzcm = 0.;
    
    vol = 0.;
    cs_rms = 0.;
    max_gpot = -1e99;
    tot_cell = 0;
    sqrt_rho = 0.;
    mean_beta = 0.;
    rms_beta = 0.;
    
    idx  = HashSearch(&hashTable,cid);

    if (idx !=-1){
      icell = clumps[idx].icell;
      jcell = clumps[idx].jcell;
      kcell = clumps[idx].kcell;
      
      ncell = clumps[idx].ncell;
      
      for (n=0; n<ncell; n++){
        i = icell[n];
        j = jcell[n];
        k = kcell[n];
        
        #if EOS != ISOTHERMAL
        temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
        #else
        temp = POW2(g_isoSoundSpeed)*KELVIN;
        #endif
    
        if (temp > SFR_TEMP_THRESH) continue;
        
        tot_cell += 1;
        
        vol += dV[k][j][i];
        m = rho[k][j][i]*dV[k][j][i];
        
        sqrt_rho += sqrt(rho[k][j][i]);
        
        mass += m;
        vxcm += m*vx[k][j][i];
        vycm += m*vy[k][j][i];
        vzcm += m*vz[k][j][i];
        
        #if EOS != ISOTHERMAL
        cs_rms += m*g_gamma*prs[k][j][i]/rho[k][j][i];
        #else
        cs_rms += m*POW2(g_isoSoundSpeed);
        #endif
        
        max_gpot = MAX(max_gpot,gpot[k][j][i]);
        
        #if (PHYSICS == MHD || PHYSICS == RMHD)
        prs_mag = POW2(d->Vc[BX1][k][j][i]) +
                  POW2(d->Vc[BX2][k][j][i]) +
                  POW2(d->Vc[BX3][k][j][i]);
        prs_mag = prs_mag/(8.*CONST_PI);
    
        #if EOS != ISOTHERMAL
        prs_therm = prs[k][j][i];
        #else
        prs_therm = rho[k][j][i]*POW2(g_isoSoundSpeed);
        #endif
    
        beta = prs_therm/prs_mag;
    
        mean_beta += m*beta;
        rms_beta += m*POW2(beta);        
        #endif
        
      }
    }
    
    
    MPI_Allreduce(MPI_IN_PLACE,&tot_cell,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&mass,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vxcm,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vycm,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vzcm,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&vol,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&cs_rms,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&sqrt_rho,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&max_gpot,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&mean_beta,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&rms_beta,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    
    if (tot_cell < CLUMP_MIN_CELL){
      if (idx != -1){
        clumps[idx].SFR = 0.;
      }
      continue;
    }
    
    vxcm = vxcm/mass;
    vycm = vycm/mass;
    vzcm = vzcm/mass;
    
    mean_dens = mass/vol;
    cs_rms = sqrt(cs_rms/mass);
    
    mean_beta = mean_beta/mass;
    rms_beta = sqrt(rms_beta/mass);
    
    egrav   = 0.;
    sigmavx = 0.;
    sigmavy = 0.;
    sigmavz = 0.;
    
    if (idx !=-1){
      
      icell = clumps[idx].icell;
      jcell = clumps[idx].jcell;
      kcell = clumps[idx].kcell;
      ncell = clumps[idx].ncell;
      
      
      for (n=0; n<ncell; n++){
        i = icell[n];
        j = jcell[n];
        k = kcell[n];
        
        #if EOS != ISOTHERMAL
        temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
        #else
        temp = POW2(g_isoSoundSpeed)*KELVIN;
        #endif
    
        if (temp > SFR_TEMP_THRESH) continue;
        
        m = rho[k][j][i]*dV[k][j][i];
        
        sigmavx += m*POW2(vx[k][j][i]-vxcm);
        sigmavy += m*POW2(vy[k][j][i]-vycm);
        sigmavz += m*POW2(vz[k][j][i]-vzcm);
        
        egrav += REDUCED_G*m*(gpot[k][j][i] - max_gpot);
      }
    }
    
    MPI_Allreduce(MPI_IN_PLACE,&sigmavx,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&sigmavy,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&sigmavz,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&egrav,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    
    sigmavx = sqrt(sigmavx/mass);
    sigmavy = sqrt(sigmavy/mass);
    sigmavz = sqrt(sigmavz/mass);
    
    sigmav = sqrt(POW2(sigmavx) + POW2(sigmavy) + POW2(sigmavz));
    ekin = 0.5*mass*POW2(sigmav);
    alpha = 2.*ekin/fabs(egrav);
    Mach = sigmav/cs_rms;
    
    double beta_coeff = 1./(1.+(1./mean_beta));
    
    #if (PHYSICS == HD || PHYSICS == RHD)
    s_crit = log(POW2(CONST_PI*phi_x*Mach)*alpha/5.);
    sigma_s = sqrt(log(1.+POW2(b_turb*Mach)));
    #elif (PHYSICS == MHD || PHYSICS == RMHD)
    s_crit = log(POW2(CONST_PI*phi_x*Mach)*alpha*beta_coeff/5.);
    sigma_s = sqrt(log(1.+POW2(b_turb*Mach)*beta_coeff ));    
    #endif
    
    SFRff = (0.5*epsilon_SFR/phi_t)*exp(3.*POW2(sigma_s)/8.)*(1.+erf((POW2(sigma_s)-s_crit)/sqrt(2.*POW2(sigma_s))));
    
    tff0 = sqrt(3.*CONST_PI/(32.*CONST_G*mean_dens*UNIT_DENSITY))/UNIT_TIME;
    
    SFR = SFRff*mass/tff0;
    
    tot_mass = SFR*g_dt;
    
    if (idx !=-1){
      clumps[idx].SFR = SFR;
      clumps[idx].alpha = alpha;
      clumps[idx].sigmav = sigmav;
      clumps[idx].Mach = Mach;
      
      ncell = clumps[idx].ncell;
      icell = clumps[idx].icell;
      jcell = clumps[idx].jcell;
      kcell = clumps[idx].kcell;
      
      for (n=0; n<ncell; n++){
        i = icell[n];
        j = jcell[n];
        k = kcell[n];
        
        #if EOS != ISOTHERMAL
        temp = (prs[k][j][i]/rho[k][j][i])*KELVIN;
        #else
        temp = POW2(g_isoSoundSpeed)*KELVIN;
        #endif
    
        if (temp > SFR_TEMP_THRESH) continue;
        
        d->deltaM[k][j][i] = (sqrt(rho[k][j][i])/sqrt_rho)*tot_mass;
      }
    }
    
    MPI_Barrier(MPI_COMM_WORLD); 
  }
  
  FreeArray1D((void *) shared_ids);
  FreeHashTable(&hashTable);
  #endif
}


#ifdef PARALLEL

int InStruct(int a, MergeType *clumps, int nclump)
{
  int i;  
  for (i=0; i<nclump; i++){
    if (a == clumps[i].acc){
      return 1;
    }
  }
  return 0;
}

void RedefineACC(Clump *clumps, int nclump, int ***acc, Grid *grid)
{
  int i, m, n;
  int offset, count;
  int *icell, *jcell, *kcell, ncell;
  
  int *glob_nclump = ARRAY_1D(g_nprocs,int);
  MPI_Allgather(&nclump,1,MPI_INT,glob_nclump,1,MPI_INT,MPI_COMM_WORLD);
  
  offset = 0;
  for (i=0; i<prank; i++){
    offset += glob_nclump[i];
  }
  
  count = offset + 1;
  for (m=0; m<nclump; m++){
    ncell = clumps[m].ncell;
    icell = clumps[m].icell;
    jcell = clumps[m].jcell;
    kcell = clumps[m].kcell;
    
    for (n=0; n<ncell; n++){
      acc[kcell[n]][jcell[n]][icell[n]] = count;
    }
    clumps[m].acc = count;
    count++;
  }
  
  FreeArray1D((void *) glob_nclump);
}

#define  MERGE_TYPE_ELEMENTS  3
MPI_Datatype ClumpMergeType()
{
  int i;
  MPI_Datatype MPI_CLUMP;
  MPI_Datatype types[MERGE_TYPE_ELEMENTS] = {MPI_INT,
                                             MPI_INT,
                                             MPI_INT};
                                             
  int blocklengths[MERGE_TYPE_ELEMENTS] = {1,1,MAX_NEIB};
  MPI_Aint offsets[MERGE_TYPE_ELEMENTS];
  
  i = 0;
  offsets[i++] = offsetof(MergeType, acc);
  offsets[i++] = offsetof(MergeType, n_neib);
  offsets[i++] = offsetof(MergeType, acc_neib);
  
  MPI_Type_create_struct(MERGE_TYPE_ELEMENTS, blocklengths, offsets, types, &MPI_CLUMP);
  MPI_Type_commit(&MPI_CLUMP);
  return MPI_CLUMP;
}

Clump *MergeSharedClumps(Clump *clumps, int *nclump1, int ***acc, double ***rho, Grid *grid)
{
  
  int i, j, k, m;
  
  int nclump = *nclump1;
  
  int nshared_loc = 0;
  MergeType *loc_clumps = (MergeType*)malloc(nshared_loc*sizeof(MergeType));
  
  for (k=KBEG; k<=KEND; k++){
    for (j=JBEG; j<=JEND; j++){
      //left side of x1 axis
      if ((acc[k][j][IBEG] != -1) && (acc[k][j][IBEG-1] != -1)){
        if (!InStruct(acc[k][j][IBEG],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[k][j][IBEG];
          info.n_neib = 1;
          info.acc_neib[0] = acc[k][j][IBEG-1];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[k][j][IBEG]){
              
              if (!In(acc[k][j][IBEG-1],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[k][j][IBEG-1];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }

      //right side of x1 axis
      if ((acc[k][j][IEND] != -1) && (acc[k][j][IEND+1] != -1)){
        if (!InStruct(acc[k][j][IEND],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[k][j][IEND];
          info.n_neib = 1;
          info.acc_neib[0] = acc[k][j][IEND+1];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[k][j][IEND]){
              
              if (!In(acc[k][j][IEND+1],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[k][j][IEND+1];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }
    }
  }
  
  for (k=KBEG; k<=KEND; k++){
    for (i=IBEG; i<=IEND; i++){
      // left side of x2 axis
      if ((acc[k][JBEG][i] != -1) && (acc[k][JBEG-1][i] != -1)){
        if (!InStruct(acc[k][JBEG][i],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[k][JBEG][i];
          info.n_neib = 1;
          info.acc_neib[0] = acc[k][JBEG-1][i];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[k][JBEG][i]){
              
              if (!In(acc[k][JBEG-1][i],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[k][JBEG-1][i];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }

      //right side of x2 axis
      if ((acc[k][JEND][i] != -1) && (acc[k][JEND+1][i] != -1)){
        if (!InStruct(acc[k][JEND][i],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[k][JEND][i];
          info.n_neib = 1;
          info.acc_neib[0] = acc[k][JEND+1][i];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[k][JEND][i]){
              
              if (!In(acc[k][JEND+1][i],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[k][JEND+1][i];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }
    }
  }
  
  for (j=JBEG; j<=JEND; j++){
    for (i=IBEG; i<=IEND; i++){
      // left side of x3 axis
      if ((acc[KBEG][j][i] != -1) && (acc[KBEG-1][j][i] != -1)){
   
        if (!InStruct(acc[KBEG][j][i],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[KBEG][j][i];
          info.n_neib = 1;
          info.acc_neib[0] = acc[KBEG-1][j][i];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[KBEG][j][i]){
              
              if (!In(acc[KBEG-1][j][i],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[KBEG-1][j][i];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }
      
      //right side of x3 axis
      if ((acc[KEND][j][i] != -1) && (acc[KEND+1][j][i] != -1)){
   
        if (!InStruct(acc[KEND][j][i],loc_clumps,nshared_loc)){
          MergeType info;
          info.acc = acc[KEND][j][i];
          info.n_neib = 1;
          info.acc_neib[0] = acc[KEND+1][j][i];
          APPEND(loc_clumps,info,nshared_loc,MergeType);
          nshared_loc++;
        }else{
          
          for (m=0; m<nshared_loc; m++){
            if (loc_clumps[m].acc == acc[KEND][j][i]){
              
              if (!In(acc[KEND+1][j][i],loc_clumps[m].acc_neib,loc_clumps[m].n_neib)){
                loc_clumps[m].acc_neib[loc_clumps[m].n_neib] = acc[KEND+1][j][i];
                loc_clumps[m].n_neib += 1;
              }
            }
          }
        }
      }
    }
  }
 
  MPI_Barrier(MPI_COMM_WORLD);
  
  int *recv_counts = ARRAY_1D(g_nprocs,int);
  
  MPI_Allgather(&nshared_loc,1,MPI_INT,recv_counts,1,MPI_INT,MPI_COMM_WORLD);
  
  int *displ = ARRAY_1D(g_nprocs,int);
  int nshared_glob = 0;
  
  for (i=0; i<g_nprocs; i++){
    displ[i] = nshared_glob;
    nshared_glob += recv_counts[i];
  }
  
  MergeType *glob_clumps = (MergeType*)malloc(nshared_glob*sizeof(MergeType));
   
  MPI_Datatype MPI_CLUMP = ClumpMergeType();
  MPI_Allgatherv(loc_clumps,nshared_loc,MPI_CLUMP,glob_clumps,recv_counts,displ,MPI_CLUMP,MPI_COMM_WORLD);
  
  MPI_Type_free(&MPI_CLUMP);
  FreeArray1D((void *) recv_counts);
  FreeArray1D((void *) displ);
  
  MergeStruct *merge_list = (MergeStruct*)malloc(nshared_glob*sizeof(MergeStruct));
  for (i=0; i<nshared_glob; i++){
    merge_list[i].acc = glob_clumps[i].acc;
    merge_list[i].n_neib = glob_clumps[i].n_neib;
    merge_list[i].acc_neib = (int*)malloc(merge_list[i].n_neib*sizeof(int));
    
    memcpy(merge_list[i].acc_neib,glob_clumps[i].acc_neib,glob_clumps[i].n_neib*sizeof(int));
  }
  
  MPI_Barrier(MPI_COMM_WORLD);
  
  free(glob_clumps);
  glob_clumps = NULL;
  free(loc_clumps);
  loc_clumps = NULL;
  
  GroupOutput groups_info = GroupNeighbors(merge_list, nshared_glob, grid);  
  GroupInfo  *groups = groups_info.groups;
  int         ngroup = groups_info.ngroup;
  
  for (i=0; i<nshared_glob; i++){
    free(merge_list[i].acc_neib);
    merge_list[i].acc_neib = NULL;
  }
  free(merge_list);
  merge_list = NULL;
  
  MPI_Barrier(MPI_COMM_WORLD);
  
  HashTable hashTable;
  InitializeHashTable(&hashTable,nclump);
  
  int key_min = INT_MAX;
  int key_max = INT_MIN;
  
  for (i=0; i<nclump; i++){
    HashInsert(&hashTable,clumps[i].id,i);
    key_min = MIN(key_min,clumps[i].id);
    key_max = MAX(key_max,clumps[i].id);
  }
  hashTable.key_min = key_min;
  hashTable.key_max = key_max;
  
  int n, ig, ic, nmember, min_id, idx;
  int ncell, nlocmax, ncell_glob;
  double rho_sum;
  
  int nclump_new = 0;
  Clump *new_clumps = (Clump*)malloc(nclump_new*sizeof(Clump));
  
  int ndelete = 0;
  int *id_delete = (int*)malloc(ndelete*sizeof(int));
  int this_proc;
  
  for (ig=0; ig<ngroup; ig++){ //loop over the global group array
    
    //find out the minimun of the acc values of the member of this group
    min_id = INT_MAX;
    
    for (i=0; i<groups[ig].nmember; i++){
      min_id = MIN(min_id,groups[ig].acc[i]);
    }
    
    //initialize a new clump structure to strore the new clump info
    INIT_CLUMP(new_clump);

    ncell = 0;
    nlocmax = 0;
    new_clump.ncell = ncell;
    new_clump.icell = (int*)malloc(ncell*sizeof(int));
    new_clump.jcell = (int*)malloc(ncell*sizeof(int));
    new_clump.kcell = (int*)malloc(ncell*sizeof(int));
    
    new_clump.nlocmax = nlocmax;
    new_clump.ilocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.jlocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.klocmax = (int*)malloc(nlocmax*sizeof(int));
    new_clump.val_locmax = (double*)malloc(nlocmax*sizeof(double));
    new_clump.val_globmax = -1e99;
    
    this_proc = NO;
    
    ncell_glob = 0.;
    rho_sum = 0.;
    
    // loop over the member clumps of this group
    for (m=0; m<groups[ig].nmember; m++){
      
      // search the index in the hastable if the member exist in this proc
      // if index != -1, the raw clump exist in this proc
      ic = HashSearch(&hashTable,groups[ig].acc[m]);
      
      // if exist, then add the clump information to new_clump
      if (ic !=-1){
        this_proc = YES;
        
        ncell += clumps[ic].ncell;
        
        new_clump.icell = realloc(new_clump.icell,ncell*sizeof(int));
        new_clump.jcell = realloc(new_clump.jcell,ncell*sizeof(int));
        new_clump.kcell = realloc(new_clump.kcell,ncell*sizeof(int));
        
        memcpy(new_clump.icell+new_clump.ncell,clumps[ic].icell,sizeof(int)*clumps[ic].ncell);
        memcpy(new_clump.jcell+new_clump.ncell,clumps[ic].jcell,sizeof(int)*clumps[ic].ncell);
        memcpy(new_clump.kcell+new_clump.ncell,clumps[ic].kcell,sizeof(int)*clumps[ic].ncell);
        
        new_clump.ncell = ncell;
        ncell_glob += ncell;
        
        nlocmax += clumps[ic].nlocmax;
        
        new_clump.ilocmax    = realloc(new_clump.ilocmax,nlocmax*sizeof(int));
        new_clump.jlocmax    = realloc(new_clump.jlocmax,nlocmax*sizeof(int));
        new_clump.klocmax    = realloc(new_clump.klocmax,nlocmax*sizeof(int));
        new_clump.val_locmax = realloc(new_clump.val_locmax,nlocmax*sizeof(double));
        
        memcpy(new_clump.ilocmax+new_clump.nlocmax,clumps[ic].ilocmax,sizeof(int)*clumps[ic].nlocmax);
        memcpy(new_clump.jlocmax+new_clump.nlocmax,clumps[ic].jlocmax,sizeof(int)*clumps[ic].nlocmax);
        memcpy(new_clump.klocmax+new_clump.nlocmax,clumps[ic].klocmax,sizeof(int)*clumps[ic].nlocmax);
        memcpy(new_clump.val_locmax+new_clump.nlocmax,clumps[ic].val_locmax,sizeof(double)*clumps[ic].nlocmax);
        
        new_clump.nlocmax = nlocmax;
        
        for (n=0; n<clumps[ic].ncell; n++){
          i = clumps[ic].icell[n];
          j = clumps[ic].jcell[n];
          k = clumps[ic].kcell[n];
          
          rho_sum += rho[k][j][i];
        }
        
        if (new_clump.val_globmax < clumps[ic].val_globmax){
          new_clump.val_globmax = clumps[ic].val_globmax;
          new_clump.iglobmax = clumps[ic].iglobmax;
          new_clump.jglobmax = clumps[ic].jglobmax;
          new_clump.kglobmax = clumps[ic].kglobmax;
        }
        APPEND(id_delete,clumps[ic].id,ndelete,int);
        ndelete++;
      }
    }

    MPI_Allreduce(MPI_IN_PLACE,&ncell_glob,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&rho_sum,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    
    // if the fragment of the shared clump is in this proc
    // add to the new_clump list with the same id of the shared clump
    if (this_proc){
      // if the total number of cells of the shared clump is greater than the threshold
      // or the maximum value of the clump is greater than threshold
      // append the clump to the final list
      if (ncell_glob > CLUMP_MIN_CELL){
        new_clump.id = min_id;
        new_clump.shared = YES;
        new_clump.ncell_glob = ncell_glob;
        new_clump.mean_dens  = rho_sum/ncell_glob;
        APPEND(new_clumps,new_clump,nclump_new,Clump);
        nclump_new++;
      }else{
        FreeClumpInfo(&new_clump);
      }
      
    }else{
      FreeClumpInfo(&new_clump);
    }
    // synchronize
    MPI_Barrier(MPI_COMM_WORLD);
  }
  
  MPI_Barrier(MPI_COMM_WORLD);

  // now add the non-shared clumps to the new_clump array
  // if they are not in the delete id list.
  int in;
  for (ic=0; ic<nclump; ic++){
    in = NO;
    for (i=0; i<ndelete; i++){
      if (clumps[ic].id == id_delete[i]){
        in = YES;
        break;
      }
    }
    if(!in){ // if the raw clump is not in the delete list
    
      //if the total number of cells of the clump is greater than the threshold
      // or the maximum value of the clump is greater than threshold
      // append the clump to the final list
      
      if (clumps[ic].ncell > CLUMP_MIN_CELL){
        nclump_new++;
        clumps[ic].shared = NO;
        new_clumps = realloc(new_clumps,nclump_new*sizeof(Clump));
        CopyClumpInfo(&new_clumps[nclump_new-1],&clumps[ic]);
        new_clumps[nclump_new-1].ncell_glob = clumps[ic].ncell;
        new_clumps[nclump_new-1].shared = NO;
        
        rho_sum = 0.;
        for (n=0; n<clumps[ic].ncell; n++){
          i = clumps[ic].icell[n];
          j = clumps[ic].jcell[n];
          k = clumps[ic].kcell[n];
          rho_sum += rho[k][j][i];
        }
        new_clumps[nclump_new-1].mean_dens = rho_sum/clumps[ic].ncell;
      }
    }
  }
  
  MPI_Barrier(MPI_COMM_WORLD);
  
  //Free the allocated memory
  FreeGroups(groups,ngroup);
  FreeHashTable(&hashTable);
  
  free(id_delete);
  id_delete = NULL;
  
  FreeClumpsData(clumps,nclump);
  
  *nclump1 = nclump_new;
  return new_clumps;
}


int *GatherSharedClumpsID(Clump *clumps, int nclump, int *nshared1, Grid *grid)
{
  int n;
  int nshared = 0;
  int *shared_id = ARRAY_1D(nshared,int);
  
  for (n=0; n<nclump; n++){
    if (clumps[n].shared == YES){
      APPEND(shared_id, clumps[n].id, nshared, int);
      nshared++;
    }
  }
  
  int i;

  int *recv_counts, *displ;
  int gsize;  

  recv_counts = ARRAY_1D(g_nprocs,int);
  MPI_Allgather(&nshared,1,MPI_INT,recv_counts,1,MPI_INT,MPI_COMM_WORLD);
  
  displ = ARRAY_1D(g_nprocs,int);
  gsize = 0;
  for (i=0; i<g_nprocs; i++){
    displ[i] = gsize;
    gsize += recv_counts[i];
  }
  
  
  int *shared_id_glob = ARRAY_1D(gsize,int);
  MPI_Allgatherv(shared_id,nshared,MPI_INT,shared_id_glob,recv_counts,displ,MPI_INT,MPI_COMM_WORLD);
  
  qsort(shared_id_glob,gsize,sizeof(int),compare);

  int nunique = 0;
  int *unique = ARRAY_1D(nunique,int);
  
  APPEND(unique,shared_id_glob[0],nunique,int);
  nunique++;
  
  int prev_value = shared_id_glob[0];
  
  for (i=1; i<gsize; i++){
    if (shared_id_glob[i] != prev_value){
      APPEND(unique,shared_id_glob[i],nunique,int);
      nunique++;
    }
    prev_value = shared_id_glob[i];
  }
  *nshared1 = nunique;


  FreeArray1D((void *) shared_id);
  FreeArray1D((void *) recv_counts);
  FreeArray1D((void *) displ);
  FreeArray1D((void *) shared_id_glob);
  
  return unique;
}
#endif
