/*  ////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Few important functions for the sink particles module.
  
  \author A. Mandal (amandal@aip.de)
  \date   April 4, 2025
  */ 

/* /////////////////////////////////////////////////////////////// */


#include "pluto.h"

/* ********************************************************************* */
void Particles_Set_GlobalIndex(Particle *p, Grid *grid)
/*!
 * Find the global index of the cell in which the particle is located
 * and set the global index (gcell) of the particle.
 *
 * \param [in, out]  p     Poniter to the Particle structure.
 * \param [in]       grid  Pointer to the grid structure.
 *
 * \return This function has no return value.
 *********************************************************************** */
{
  int i, j, k;
  
  i = p->cell[IDIR];
  j = p->cell[JDIR];
  k = p->cell[KDIR];
  
  p->gcell[IDIR] = grid->beg[IDIR] + (i-IBEG);
  p->gcell[JDIR] = grid->beg[JDIR] + (j-JBEG);
  p->gcell[KDIR] = grid->beg[KDIR] + (k-KBEG);
}

/* ********************************************************************* */
Particle *GatherAllParticles(Data *d, Grid *grd)
/*!
 * Gather all particles from all processors to all processors.
 * 
 * \param [in]  d     Pointer to the data structure.
 * \param [in]  grd   Pointer to the grid structure.
 *
 * \return This function returns an array of Particle structure
 *         representing each particle in the simulation.
 *********************************************************************** */
{
  int          i, np_glob, nsendP;
  int          *recvcnt, *displs;
  particleNode *curr, *next;
  particleNode **pstack;
  Particle     *sendP, *totalP;


  np_glob = (int) p_nparticles;

  #ifdef PARALLEL
    nsendP = 0;

    pstack = ARRAY_1D(p_nparticles, particleNode *);

    curr = d->PHead;
    while (curr != NULL){
      next = curr->next;
      pstack[nsendP++] = curr;
      curr = next;
    }

    MPI_Allreduce(&nsendP,&np_glob,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);

    recvcnt = (int *)malloc(g_nprocs*sizeof(int));
    MPI_Allgather(&nsendP,1,MPI_INT,recvcnt,1,MPI_INT,MPI_COMM_WORLD);

    displs = ARRAY_1D(g_nprocs,int);

    displs[0] = 0;
    for (i=1; i<g_nprocs; i++) displs[i] = displs[i-1] + recvcnt[i-1];

    sendP  = ARRAY_1D(nsendP, Particle);
    totalP = ARRAY_1D(np_glob,Particle);

    for (i=0; i<nsendP; i++) sendP[i] = pstack[i]->p;

    MPI_Allgatherv(sendP,nsendP,MPI_PARTICLE,totalP,recvcnt,displs,MPI_PARTICLE,MPI_COMM_WORLD);

    FreeArray1D((void *) pstack);
    FreeArray1D((void *) recvcnt);
    FreeArray1D((void *) sendP);
    FreeArray1D((void *) displs);
  #else
    totalP = ARRAY_1D(np_glob, Particle);
    i=0;
    curr = d->PHead;
    while (curr != NULL){
      next = curr->next;
      totalP[i++] = curr->p;
      curr = next;
    }
  #endif

  return totalP;
}

/* ********************************************************************* */
void ConvertForceFromCartesian(double Fi, double Fj, double Fk, 
                               double x1, double x2, double x3, 
                               double *fi, double *fj, double *fk)
/*!
 * Convert components of the force in the Cartesian system to the chosen
 * geometry using unit vector manipulations.
 *
 * \param [in]      Fi  Component of force along IDIR in Cartesian.
 * \param [in]      Fj  Component of force along JDIR in Cartesian.
 * \param [in]      Fk  Component of force along KDIR in Cartesian.
 * \param [in]      x1  x1 coorinate in the chosen geometry.
 * \param [in]      x2  x2 coorinate in the chosen geometry.
 * \param [in]      x3  x3 coorinate in the chosen geometry.
 * \param [in, out] fi  Pointer to the IDIR component of the force in 
 *                      the chosen geometry.
 * \param [in, out] fj  Pointer to the JDIR component of the force in 
 *                      the chosen geometry.
 * \param [in, out] fk  Pointer to the KDIR component of the force in 
 *                      the chosen geometry.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  #if DIMENSIONS == 1
    *fi = Fi;
  #elif DIMENSIONS == 2
    #if GEOMETRY == CARTESIAN
      *fi = Fi;
      *fj = Fj;
    #elif GEOMETRY == POLAR
      *fi =  Fi*cos(x2) + Fj*sin(x2);
      *fj = -Fi*sin(x2) + Fj*cos(x2);    
    #elif GEOMETRY == CYLINDRICAL
      *fi = Fi;
      *fj = Fj;
    #elif GEOMETRY == SPHERICAL
      *fi =  Fi*cos(x2) + Fj*sin(x2);
      *fj = -Fi*sin(x2) + Fj*cos(x2);
    #endif
  #elif DIMENSIONS == 3
    #if GEOMETRY == CARTESIAN
      *fi = Fi;
      *fj = Fj;
      *fk = Fk;
    #elif GEOMETRY == POLAR
      *fi =  Fi*cos(x2) + Fj*sin(x2);
      *fj = -Fi*sin(x2) + Fj*cos(x2);
      *fk =  Fk;
    #elif GEOMETRY == SPHERICAL
      *fi =  Fi*sin(x2)*cos(x3) + Fj*sin(x2)*sin(x3) + Fk*cos(x2);
      *fj =  Fi*cos(x2)*cos(x3) + Fj*cos(x2)*sin(x3) - Fk*sin(x2);
      *fk = -Fi*sin(x3) + Fj*cos(x3);
    #endif  
  #endif
}

/* ********************************************************************* */
void ConvertForceToCartesian(double fi, double fj, double fk, 
                             double x1, double x2, double x3, 
                             double *Fi, double *Fj, double *Fk)
/*!
 * Convert components of the force in the given geometry to the
 * Cartesian system using unit vector manipulations.
 *
 * \param [in]       fi  Component of force along IDIR in 
 *                       the chosen geometry.
 * \param [in]       fj  Component of force along JDIR in 
 *                       the chosen geometry.
 * \param [in]       fk  Component of force along KDIR in 
 *                       the chosen geometry.
 * \param [in]       x1  x1 coorinate in the chosen geometry.
 * \param [in]       x2  x2 coorinate in the chosen geometry.
 * \param [in]       x3  x3 coorinate in the chosen geometry.
 * \param [in, out]  Fi  Pointer to the IDIR component of the force
 *                       in Cartesian.
 * \param [in, out]  Fj  Pointer to the JDIR component of the force
 *                       in Cartesian.
 * \param [in, out]  Fk  Pointer to the KDIR component of the force
 *                       in Cartesian.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  #if DIMENSIONS == 1
    *Fi = fi;
  #elif DIMENSIONS == 2
    #if GEOMETRY == CARTESIAN
      *Fi = fi;
      *Fj = fj;
    #elif GEOMETRY == POLAR
      *Fi =  fi*cos(x2) - fj*sin(x2);
      *Fj =  fi*sin(x2) + fj*cos(x2);    
    #elif GEOMETRY == CYLINDRICAL
      *Fi = fi;
      *Fj = fj;
    #elif GEOMETRY == SPHERICAL
      *Fi =  fi*cos(x2) - fj*sin(x2);
      *Fj =  fi*sin(x2) + fj*cos(x2);
    #endif
  #elif DIMENSIONS == 3
    #if GEOMETRY == CARTESIAN
      *Fi = fi;
      *Fj = fk;
      *Fk = fk;
    #elif GEOMETRY == POLAR
      *Fi =  fi*cos(x2) - fj*sin(x2);
      *Fj =  fi*sin(x2) + fj*cos(x2);
      *Fk =  fk;
    #elif GEOMETRY == SPHERICAL
      *Fi =  fi*sin(x2)*cos(x3) + fj*cos(x2)*cos(x3) - fk*sin(x3);
      *Fj =  fi*sin(x2)*sin(x3) + fj*cos(x2)*sin(x3) + fk*cos(x3);
      *Fk =  fi*cos(x2) - fj*sin(x2);
    #endif  
  #endif
}

/* ********************************************************************* */
void ConvertVelocityToCartesian(double vi, double vj, double vk,
                                double x1, double x2, double x3,
                                double *vci, double *vcj, double *vck)
/*!
 * Convert components of the velocity in the given geometry to the
 * Cartesian system using unit vector manipulations.
 *
 * \param [in]       vi   Component of velocity along IDIR in 
 *                        the chosen geometry.
 * \param [in]       vj   Component of velocity along JDIR in 
 *                        the chosen geometry.
 * \param [in]       vk   Component of velocity along KDIR in 
 *                        the chosen geometry.
 * \param [in]       x1   x1 coorinate in the chosen geometry.
 * \param [in]       x2   x2 coorinate in the chosen geometry.
 * \param [in]       x3   x3 coorinate in the chosen geometry.
 * \param [in, out]  vci  Pointer to the IDIR component of the velocity
 *                        in Cartesian.
 * \param [in, out]  vcj  Pointer to the JDIR component of the velocity
 *                        in Cartesian.
 * \param [in, out]  vck  Pointer to the KDIR component of the velocity 
 *                        in Cartesian.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  #if DIMENSIONS == 1
    *vci = vi;
  #elif DIMENSIONS == 2
    #if GEOMETRY == CARTESIAN
      *vci = vi;
      *vcj = vj;
    #elif GEOMETRY == POLAR
      *vci =  vi*cos(x2) - x1*vj*sin(x2);
      *vcj =  vi*sin(x2) + x1*vj*cos(x2);    
    #elif GEOMETRY == CYLINDRICAL
      *vci = vi;
      *vcj = vj;
    #elif GEOMETRY == SPHERICAL
      *vci =  vi*cos(x2) - x1*vj*sin(x2);
      *vcj =  vi*sin(x2) + x1*vj*cos(x2);
    #endif
  #elif DIMENSIONS == 3
    #if GEOMETRY == CARTESIAN
      *vci = vi;
      *vcj = vj;
      *vck = vk;
    #elif GEOMETRY == POLAR
      *vci =  vi*cos(x2) - x1*vj*sin(x2);
      *vcj =  vi*sin(x2) + x1*vj*cos(x2);
      *vck =  vk;
    #elif GEOMETRY == SPHERICAL
      *vci =  vi*sin(x2)*cos(x3) + x1*vj*cos(x2)*cos(x3) - x1*sin(x2)*vk*sin(x3);
      *vcj =  vi*sin(x2)*sin(x3) + x1*vj*cos(x2)*sin(x3) + x1*sin(x2)*vk*cos(x3);
      *vck =  vi*cos(x2) - x1*vj*sin(x2);
    #endif
  #endif
}

/* ********************************************************************* */
void ConvertVelocityFromCartesian(double vci, double vcj, double vck,
                                  double x1, double x2, double x3,
                                  double *vi, double *vj, double *vk)
/*!
 * Convert components of the velocity in the given geometry to the
 * Cartesian system using unit vector manipulations.
 *
 * \param [in]       vci  Component of velocity along IDIR in Cartesian.
 * \param [in]       vcj  Component of velocity along JDIR in Cartesian.
 * \param [in]       vck  Component of velocity along KDIR in Cartesian.
 * \param [in]       x1   x1 coorinate in the chosen geometry.
 * \param [in]       x2   x2 coorinate in the chosen geometry.
 * \param [in]       x3   x3 coorinate in the chosen geometry.
 * \param [in, out]  vi   Pointer to the IDIR component of the velocity
 *                        in the chosen geometry.
 * \param [in, out]  vj   Pointer to the JDIR component of the velocity
 *                        in the chosen geometry.
 * \param [in, out]  vk   Pointer to the KDIR component of the velocity 
 *                        in the chosen geometry.
 *
 * \return  This function has no return value.
 *********************************************************************** */
{
  #if DIMENSIONS == 1
    *vi = vci;
  #elif DIMENSIONS == 2
    #if GEOMETRY == CARTESIAN
      *vi = vci;
      *vj = vcj;
    #elif GEOMETRY == POLAR
      *vi =  vci*cos(x2) + vcj*sin(x2);
      *vj =  (-vci*sin(x2) + vcj*cos(x2))/x1;    
    #elif GEOMETRY == CYLINDRICAL
      *vi = vci;
      *vj = vcj;
    #elif GEOMETRY == SPHERICAL
      *vi =  vci*cos(x2) + vcj*sin(x2);
      *vj =  (-vci*sin(x2) + vcj*cos(x2))/x1;    
    #endif
  #elif DIMENSIONS == 3
    #if GEOMETRY == CARTESIAN
      *vi = vci;
      *vj = vcj;
      *vk = vck;
    #elif GEOMETRY == POLAR
      *vi =   vci*cos(x2) + vcj*sin(x2);
      *vj =  (-vci*sin(x2) + vcj*cos(x2))/x1;    
      *vk =   vck;
    #elif GEOMETRY == SPHERICAL
      *vi =  vci*sin(x2)*cos(x3) + vcj*sin(x2)*sin(x3) +  vck*cos(x2);
      *vj =  (vci*cos(x2)*cos(x3) + vcj*cos(x2)*sin(x3) - vck*sin(x2))/x1;
      *vk =  (-vci*sin(x3) + vcj*cos(x3))/(x1*sin(x2));
    #endif  
  #endif
}
