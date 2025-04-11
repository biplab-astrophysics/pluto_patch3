/* ///////////////////////////////////////////////// */
/*!
  \brief Function to merge sink particles 

  \author A. Mandal
  \date  July 25, 2023
  */
/* //////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
void SinkMerge(Data *d, Grid *grid)
/*!
 *********************************************************************** */
{
  int          i, dir, np, np1, np2;
  int          id1, id2, count;
  Particle     *allP, *p, *p1, *p2;
  particleNode *curr, *next;
  double       r_acc, min_cell_length = 1.e99, dx, dy, dz, inner_r_accr;
  int          *pcount, *delete_id, *keep_id, *merged_check, **plist;
  double       *keep_mass, *keep_xcm, *keep_ycm, *keep_zcm, *keep_vxcm, *keep_vycm, *keep_vzcm;
  double       *keep_angx, *keep_angy, *keep_angz, *keep_mdot;
  int          merge_count, ndelete, nkeep;
  double       rad, mass, vxcm, vycm, vzcm, xcm, ycm, zcm, angx, angy, angz, mdot;
  double       vrad, egrav, ekin, etot, vxcm1, vycm1, vzcm1, m1, m2;
  double       vx1, vy1, vz1, vx2, vy2, vz2, new_mass;
  double       x_old, y_old, z_old;
  long int     np_glob;
  
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  r_acc = SINK_MERGE_RADIUS*min_cell_length;
  
  allP = GatherAllParticles(d, grid);
  np_glob = p_nparticles;

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles, &np_glob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  #endif
  
  pcount       = ARRAY_1D(np_glob, int);
  keep_id      = ARRAY_1D(np_glob, int);
  delete_id    = ARRAY_1D(np_glob, int);
  merged_check = ARRAY_1D(np_glob, int);
  plist        = ARRAY_2D(np_glob, np_glob, int);

  
  keep_mass = ARRAY_1D(np_glob, double);
  keep_vxcm = ARRAY_1D(np_glob, double);
  keep_vycm = ARRAY_1D(np_glob, double);
  keep_vzcm = ARRAY_1D(np_glob, double);
  keep_xcm  = ARRAY_1D(np_glob, double);
  keep_ycm  = ARRAY_1D(np_glob, double);
  keep_zcm  = ARRAY_1D(np_glob, double);
  keep_angx = ARRAY_1D(np_glob, double);
  keep_angy = ARRAY_1D(np_glob, double);
  keep_angz = ARRAY_1D(np_glob, double);
  keep_mdot = ARRAY_1D(np_glob, double);
  
  /* intially merged_check value for all particles to FALSE */
  for (np=0; np<np_glob; np++) merged_check[np] = 0;
  
  
  if (prank ==0){
    /* find numer of particles inside r_acc */
    for (np1=0; np1<np_glob; np1++){
      p1 = &(allP[np1]);
      id1 = p1->id;
      
      count = 0;
      for (np2=0; np2<np_glob; np2++){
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
            plist[np1][count] = p2->id;
            count++;
          }
        }
      }
      pcount[np1] = count;
    }
    ndelete = 0;
    nkeep = 0;
    
    for (np1=0; np1<np_glob; np1++){
      mass = 0.0;
      xcm = 0.0;
      ycm = 0.0;
      zcm = 0.0;
    
      vxcm = 0.0;
      vycm = 0.0;
      vzcm = 0.0;
      
      angx = 0.0;
      angy = 0.0;
      angz = 0.0;
      mdot = 0.0;
      
      p1 = &(allP[np1]);
      
      if (merged_check[np1] == YES) continue;
      
      for (merge_count=0; merge_count<pcount[np1]; merge_count++){
        for (np2=0; np2<np_glob; np2++){
          p2 = &(allP[np2]);
          
          if (merged_check[np2] == YES) continue;
          if (p2->id == plist[np1][merge_count]){
            
            dx =  p2->coord[IDIR]-p1->coord[IDIR];
            dy =  p2->coord[JDIR]-p1->coord[JDIR] ;
            dz =  p2->coord[KDIR]-p1->coord[KDIR];
            
            m1 = p1->mass;
            vx1 = p1->coord[IDIR];
            vy1 = p1->coord[JDIR];
            vz1 = p1->coord[KDIR];
          
            m2 = p2->mass;
            vx2 = p2->coord[IDIR];
            vy2 = p2->coord[JDIR];
            vz2 = p2->coord[KDIR];
          
            #if SINK_BOUNDARY == PERIODIC
              CorrectForPeriodicBC(&dx,&dy,&dz);
            #endif
            
            rad = sqrt(dx*dx + dy*dy + dz*dz);
            
            inner_r_accr = 0.2*r_acc;
            
            if (rad > 0){
              vrad = (dx*(vx2-vx1) + dy*(vy2-vy1) + dz*(vz2-vz1));
            }else{
              vrad = -1e99;
            }
            
            if (vrad < 0){
              if (rad >0){
                egrav = -REDUCED_G*m1*m2*((1.0/rad)-(1.0/r_acc));
              }else{
                egrav = -1e99;
              }
            }
            
            new_mass = m1+m2;
            vxcm1 = (m1*vx1 + m2*vx2)/new_mass;
            vycm1 = (m1*vy1 + m2*vy2)/new_mass;
            vzcm1 = (m1*vz1 + m2*vz2)/new_mass;
          
            ekin = 0.5*(m1*(POW2(vx1-vxcm1)+POW2(vy1-vycm1)+POW2(vz1-vzcm1))+m2*(POW2(vx2-vxcm1)+POW2(vy2-vycm1)+POW2(vz2-vycm1)));
          
            etot = egrav+ekin;
            
            if (rad< inner_r_accr){
   
              mass += p2->mass;
              xcm  += p2->mass*dx;
              ycm  += p2->mass*dy;
              zcm  += p2->mass*dz;
            
              vxcm += p2->mass*(p2->speed[IDIR]-p1->speed[IDIR]);
              vycm += p2->mass*(p2->speed[JDIR]-p1->speed[JDIR]);
              vzcm += p2->mass*(p2->speed[KDIR]-p1->speed[KDIR]);
              
              angx += m2*(dy*vz2 - dz*vy2);
              angy += m2*(dz*vx2 - dx*vz2);
              angz += m2*(dx*vy2 - dy*vx2);
              
              delete_id[ndelete] = p2->id;
              ndelete++;
              printf("         SinkMerge: particles with id %d has been merged to id %d\n",p2->id,p1->id);
              merged_check[np2] = YES;
            }
          }
        }
      }
      x_old = p1->coord[IDIR];
      y_old = p1->coord[JDIR];
      z_old = p1->coord[KDIR];
      
      mass += p1->mass;
      
      xcm = xcm/mass;
      ycm = ycm/mass;
      zcm = zcm/mass;
      
      vxcm = vxcm/mass;
      vycm = vycm/mass;
      vzcm = vzcm/mass;
      
      xcm += p1->coord[IDIR];
      ycm += p1->coord[JDIR];
      zcm += p1->coord[KDIR];
      
      vxcm += p1->speed[IDIR];
      vycm += p1->speed[JDIR];
      vzcm += p1->speed[KDIR];
      
      angx += p1->angmom[IDIR] - p1->mass*((ycm-y_old)*vzcm - (zcm-z_old)*vycm);
      angy += p1->angmom[JDIR] - p1->mass*((zcm-z_old)*vxcm - (xcm-x_old)*vzcm);
      angz += p1->angmom[KDIR] - p1->mass*((xcm-x_old)*vycm - (ycm-y_old)*vxcm);
      
      keep_mass[nkeep] = mass;
      
      if (pcount[np1] <= 0){
        keep_mdot[nkeep] = p1->mdot;
      }else{
        keep_mdot[nkeep] = (mass-p1->mass)/g_dt;
      }
      
      keep_xcm[nkeep] = xcm;
      keep_ycm[nkeep] = ycm;
      keep_zcm[nkeep] = zcm;
      
      keep_vxcm[nkeep] = vxcm;
      keep_vycm[nkeep] = vycm;
      keep_vzcm[nkeep] = vzcm;
      
      keep_angx[nkeep] = angx;
      keep_angy[nkeep] = angy;
      keep_angz[nkeep] = angz;
      
      keep_id[nkeep] = p1->id;
      nkeep++;
    }
  }
  
  #ifdef PARALLEL
    MPI_Bcast(&nkeep,1,MPI_INT,0,MPI_COMM_WORLD);
    MPI_Bcast(&ndelete,1,MPI_INT,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_id,np_glob,MPI_INT,0,MPI_COMM_WORLD);
    MPI_Bcast(delete_id,np_glob,MPI_INT,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_mass,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_mdot,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_xcm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_ycm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_zcm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_vxcm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_vycm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_vzcm,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_angx,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_angy,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Bcast(keep_angz,np_glob,MPI_DOUBLE,0,MPI_COMM_WORLD);
  #endif
  
  for (i=0; i<nkeep; i++){
    PARTICLES_LOOP(curr,d->PHead){
      p = &(curr->p);
      
      if (p->id == keep_id[i]){
        p->mass        = keep_mass[i];
        p->mdot        = keep_mdot[i];
        
        p->coord[IDIR] = keep_xcm[i];
        p->coord[JDIR] = keep_ycm[i];
        p->coord[KDIR] = keep_zcm[i];
        
        p->speed[IDIR] = keep_vxcm[i];
        p->speed[JDIR] = keep_vycm[i];
        p->speed[KDIR] = keep_vzcm[i];
        
        p->angmom[IDIR] = keep_angx[i];
        p->angmom[JDIR] = keep_angy[i];
        p->angmom[KDIR] = keep_angz[i];
        
        Particles_LocateCell(p->coord,p->cell,grid);
      }
    }
  }

  for (i=0; i<ndelete; i++){
    curr = d->PHead;
    while (curr !=NULL){
      p = &(curr->p);
      next = curr->next;
      
      if (p->id == delete_id[i]) Particles_Destroy(curr,d);
      
      curr = next;
      
    }
  }

  Particles_Boundary(d, grid);
  Particles_BoundaryExchange(d,grid);
  
  FreeArray1D((void *) allP);
  FreeArray1D((void *) pcount);
  FreeArray1D((void *) keep_id);
  FreeArray1D((void *) delete_id);
  FreeArray1D((void *) merged_check);
  FreeArray2D((void **) plist);
  
  FreeArray1D((void *) keep_mass);
  FreeArray1D((void *) keep_mdot);
  FreeArray1D((void *) keep_xcm);
  FreeArray1D((void *) keep_ycm);
  FreeArray1D((void *) keep_zcm);
  FreeArray1D((void *) keep_vxcm);
  FreeArray1D((void *) keep_vycm);
  FreeArray1D((void *) keep_vzcm);
  FreeArray1D((void *) keep_angx);
  FreeArray1D((void *) keep_angy);
  FreeArray1D((void *) keep_angz);
  
}
