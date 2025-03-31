#include "pluto.h"

void SinkMerge(Data *d, Grid *grid)
{
  int          i, dir, np, np1, np2, np_glob;
  int          id1, id2, count;
  Particle     *allP, *p, *p1, *p2;
  particleNode *curr, *next;
  double       r_acc, min_cell_length = 1.e99, dx, dy, dz;
  int          *pcount, *delete_id, *keep_id, *merged_check, **plist;
  double       *keep_mass, *keep_xcm, *keep_ycm, *keep_zcm, *keep_vxcm, *keep_vycm, *keep_vzcm, *keep_lx, *keep_ly, *keep_lz;
  int          merge_count, ndelete, nkeep;
  double       rad, mass, vxcm, vycm, vzcm, xcm, ycm, zcm;
  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  r_acc = SINK_MERGE_RADIUS*min_cell_length;
  
  allP = GatherAllParticles(d, grid);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  int *merged_check = ARRAY_1D(np_glob,int);
  int *keep_id      = ARRAY_1D(np_glob,int);
  int *delete_id    = ARRAY_1D(np_glob,int);
  
  double *keep_mass = ARRAY_1D(np_glob,double);
  double *keep_xcm  = ARRAY_1D(np_glob,double);
  double *keep_ycm  = ARRAY_1D(np_glob,double);
  double *keep_zcm  = ARRAY_1D(np_glob,double);
  double *keep_vxcm = ARRAY_1D(np_glob,double);
  double *keep_vycm = ARRAY_1D(np_glob,double);
  double *keep_vzcm = ARRAY_1D(np_glob,double);
  double *keep_lx   = ARRAY_1D(np_glob,double);
  double *keep_ly   = ARRAY_1D(np_glob,double);
  double *keep_lz   = ARRAY_1D(np_glob,double);
  
  for (np=0; np<np_glob; np++){
    merged_check[np] = NO;
  }
  
  
  if (prank==0){
    printf("Starting to merge sink particles\n");
    
    nkeep   = 0;
    ndelete = 0;
    
    while(np1 < np_glob){
      p1 = &(allP[np1]);
      id1 = p1->id;
      
      if (merged_check[np1] == YES) continue;
      
      np2 = np1 + 1;
      while (np2 < np_glob){
        p2 = &(allP[np2]);
        id2 = p2->id;
        
        if (id1 != id2){
        
          dx = p1->coord[IDIR] - p2->coord[IDIR];
          dy = p1->coord[JDIR] - p2->coord[JDIR];
          dz = p1->coord[KDIR] - p2->coord[KDIR];
        
          #if SINK_BOUNDARY == PERIODIC
            CorrectForPeriodicBC(&dx,&dy,&dz);
          #endif
        
          rad = sqrt(dx*dx + dy*dy + dz*dz);
        
          if (rad < r_acc){
            m1 = p1->mass;
            vx1 = p1->coord[IDIR];
            vy1 = p1->coord[JDIR];
            vz1 = p1->coord[KDIR];
          
            m2 = p2->mass;
            vx2 = p2->coord[IDIR];
            vy2 = p2->coord[JDIR];
            vz2 = p2->coord[KDIR];
          
            if (rad > 0){
              vrad = (dx*(vx2-vx1) + dy*(vy2-vy1) + dz*(vz2-vz1));
            }else{
              vrad = -1.e99;
            }
          
            if (vrad < 0){
              if (rad >0){
                egrav = -REDUCED_G*m1*m2*((1.0/rad)-(1.0/r_acc));
              }else{
                egrav = -1e99;
              }
            }
            
            new_mass = m1+m2;
            vxcm = (m1*vx1 + m2*vx2)/new_mass;
            vycm = (m1*vy1 + m2*vy2)/new_mass;
            vzcm = (m1*vz1 + m2*vz2)/new_mass;
          
            ekin = 0.5*(m1*(POW2(vx1-vxcm)+POW2(vy1-vycm)+POW2(vz1-vzcm))+m2*(POW2(vx2-vxcm)+POW(vy2-vycm)+POW(vz2-vycm)));
          
            etot = egrav+ekin;
          
            if (etot < 0.){
              keep_mass[nkeep] = new_mass;
              keep_xcm[nkeep]  = (m1*p1->coord[IDIR] + m2*p2->coord[IDIR])/new_mass;
              keep_ycm[nkeep]  = (m1*p1->coord[JDIR] + m2*p2->coord[JDIR])/new_mass;
              keep_zcm[nkeep]  = (m1*p1->coord[KDIR] + m2*p2->coord[KDIR])/new_mass;
              keep_vxcm[nkeep] = vxcm;
              keep_vycm[nkeep] = vycm;
              keep_vzcm[nkeep] = vzcm;
              
              if (m1>m2){
                if (!merged_check[np1]){
                  keep_id[nkeep] = id1;
                  nkeep++;
                  merged_check[np1] = YES;
                }
                if (!merged_check[np2]){
                  delete_id[ndelete] = id2;
                  ndelete++;
                  merged_check[np2] = YES;
                }
              }else{
                if (!merged_check[np2]){
                  keep_id[nkeep] = id2;
                  nkeep++;
                  merged_check[np2] = YES;
                }
                if (!merged_check[np1]){
                  delete_id[ndelete] = id1;
                  ndelete++;
                  merged_check[np1] = YES;
                }
                ikeep = np2;
                idelete = np1;
              }
            }
          }
        }
        np2 = np2 + 1;
      }
      if (!merged_check[np1]){
        keep_id[nkeep] = id1;
        nkeep += 1;
        merged_check[np1] = YES;
      }
      np1 = np1 + 1;
    }
  }

  FreeArray1D((void *) merged_check);
  FreeArray1D((void *) keep_id);
  FreeArray1D((void *) delete_id);
  FreeArray1D((void *) keep_mass);
  FreeArray1D((void *) keep_xcm);
  FreeArray1D((void *) keep_ycm);
  FreeArray1D((void *) keep_zcm);
  FreeArray1D((void *) keep_vxcm);
  FreeArray1D((void *) keep_vycm);
  FreeArray1D((void *) keep_vzcm);
  FreeArray1D((void *) keep_lx);
  FreeArray1D((void *) keep_ly);
  FreeArray1D((void *) keep_lz);

}
