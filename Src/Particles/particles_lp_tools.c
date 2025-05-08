/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Collection of tools for the LAGRANGIAN particle module
        at particle positions.
 
 \authors  B. Vaidya (bvaidya@unito.it)\n
           A. Mignone (mignone@to.infn.it)
           D. Mukherjee
           
 \date     July 4, 2019
 */
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

void Particles_LP_ExchangeFlag(char ***, int, Grid *);
/* ********************************************************************* */
void Particles_LP_FixValue(Particle *pl, particleProbe *probe, Data *d, Grid *grid) 
/*!
 * This function finds the cell of the particles and fix all the phisical
 * variables, interpolating them on the particle coordinates.
 * Call this routine only after pl->coor have been correctly initialized or 
 * calculated.
 *
 *  \param [in]    pl         Pointer to the Particle.
 *  \param [in]    d          Pointer to the Data structure.
 *  \param [in]    grid       Pointer to the PLUTO grid structure.
 *********************************************************************** */ 
{
  int  i,j,k, dir, indx[3];
  static double ***wts;

  if (wts == NULL) wts = ARRAY_BOX (-1, 1, -1, 1, -1, 1, double);
  
  Particles_GetWeights(pl, pl->cell, wts, grid);  

  probe->vg[RHO] = Particles_Interpolate(d->Vc[RHO], wts, pl->cell);
  probe->vg[VX1] = Particles_Interpolate(d->Vc[VX1], wts, pl->cell);
  probe->vg[VX2] = Particles_Interpolate(d->Vc[VX2], wts, pl->cell);
  probe->vg[VX3] = Particles_Interpolate(d->Vc[VX3], wts, pl->cell);
  #if HAVE_ENERGY
  probe->vg[PRS] = Particles_Interpolate(d->Vc[PRS], wts, pl->cell);
  #endif

  #if PHYSICS == MHD || PHYSICS == RMHD
  probe->vg[BX1] = Particles_Interpolate(d->Vc[BX1], wts, pl->cell);
  probe->vg[BX2] = Particles_Interpolate(d->Vc[BX2], wts, pl->cell);
  probe->vg[BX3] = Particles_Interpolate(d->Vc[BX3], wts, pl->cell);
  #endif

  pl->density     = probe->vg[RHO]; 
  pl->speed[IDIR] = probe->vg[VX1];
  pl->speed[JDIR] = probe->vg[VX2];
  pl->speed[KDIR] = probe->vg[VX3];

#if PARTICLES_LP_SPECTRA == YES     
  #if HAVE_ENERGY
  pl->pressure = probe->vg[PRS];
  #endif
  pl->lorG = 1.0;

  #if PHYSICS == MHD || PHYSICS == RMHD
  double Btot2, Utot2, udotB;
  double *B = probe->vg + BX1;
  double *v = probe->vg + VX1;

  pl->mag[0] = probe->vg[BX1];
  pl->mag[1] = probe->vg[BX2];
  pl->mag[2] = probe->vg[BX3];

  Btot2 = DOT_PRODUCT(B, B);
  udotB = DOT_PRODUCT(v, B);
     
  #if PHYSICS == RMHD
  Utot2 = DOT_PRODUCT(v, v);
  pl->lorG = 1.0/sqrt(1.0 - Utot2);
  Btot2 = Btot2/(pl->lorG*pl->lorG) + udotB*udotB;
  #endif  
   
  /* -- Here the B2 total B field is used as particles are assumed isotropic -- */
  
  double Urad, Umag, zeta, Tcmb = 2.728;  
  Urad = 4.0*(CONST_sigma/CONST_c)*(pow(Tcmb*(1. + PARTICLES_LP_ICCMBZ), 4.0)); 
  Umag = Btot2*UNIT_MAGFIELD*UNIT_MAGFIELD;                                                
  zeta = MIN(Urad/Umag, 5000.); /* This is to avoid in regions with B = 0.0, !! 5000 is arbitary high number ?? !!*/
  pl->cr = SYNCHROTRON_CONST*Btot2*(1.0 + zeta);
                
  #endif /* PHYSICS == MHD || PHYSICS == RMHD */
  
#endif /* PARTICLES_LP_SPECTRA */

}

#if PARTICLES_LP_SPECTRA == YES
/* ********************************************************************* */
void Particles_LP_IntegrateSpectra(Particle *pl, double density, double *totE)
/*!
 * 
 * Integrate particle spectrum to give total energy. 
 *
 * \param [in] d        Pointer to the Particle structure
 * \param [in] density  The fluid density interpolated on the particle.
 *                      This must be provided even in pl->density is present,
 *                      because IntegrateSpectra is called before LP_FIX 
 *                      at one time.
 * \param [out] totE    Integration of N(e)*e*de.
 *
  *********************************************************************** */
{
  int    e;
  double scrh, Emid, Neng_sum; 

  Neng_sum = 0.0;
  for(e = 0; e < PARTICLES_LP_NEBINS; e++){
    scrh = pl->chi[e]*(pl->eng[e+1] - pl->eng[e]);

  /* --------------------------------------------
     Define energy as linear mid-point of bins
     -------------------------------------------- */

    Emid = 0.5*(pl->eng[e] + pl->eng[e+1]); 
    Neng_sum   += scrh*Emid;
  }
  *totE = Neng_sum*density;
}

/* ********************************************************************* */
void Particles_LP_FlagShock(Data *d, char ***flag2, Grid *grid)
/*!
 * Flag cells that are shocked. The condition used is same as that
 * used for the fluid. i.e., divV < 0.0, |GradP|/P > Threshold.
 *
 * \param [in]  d      Pointer to the data structure
 * \param [in]  grid   Pointer to the grid structure
 * \param [out] flag2 3D Array of the flagged zones.
 *
 *********************************************************************** */
{
  int  i, j, k, nv;
  double divv, gradp, pt_min;
  double dpx1, pt_min1, dvx1;
  double dpx2, pt_min2, dvx2;
  double dpx3, pt_min3, dvx3;
  DIM_EXPAND(double ***vx1 = d->Vc[VX1];  ,
           double ***vx2 = d->Vc[VX2];  , 
           double ***vx3 = d->Vc[VX3];)
   
  double *dx1 = grid->dx[IDIR];
  double *dx2 = grid->dx[JDIR];
  double *dx3 = grid->dx[KDIR];
 
  double ***Ax1 = grid->A[IDIR];
  double ***Ax2 = grid->A[JDIR];
  double ***Ax3 = grid->A[KDIR];

  static double ***pt;
  static char   ***flag_buf;
  int i1, j1, k1;
  int nbuf = 4;

/* --------------------------------------------------------
   0. Allocate memory
   -------------------------------------------------------- */

  if (pt == NULL) {
    pt       = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    flag_buf = ARRAY_BOX(KBEG-nbuf, KEND+nbuf,
                         JBEG-nbuf, JEND+nbuf,
                         IBEG-nbuf, IEND+nbuf, char);
  }  
  
/* --------------------------------------------------------
   1. Reset all zones to zero and compute total
      pressure and flag.
   -------------------------------------------------------- */

  for (k = KBEG-nbuf; k <= KEND+nbuf; k++){
  for (j = JBEG-nbuf; j <= JEND+nbuf; j++){
  for (i = IBEG-nbuf; i <= IEND+nbuf; i++){
    flag_buf[k][j][i] = 0;
  }}}

  TOT_LOOP(k,j,i){
    flag2[k][j][i] = 0;
    #if EOS == ISOTHERMAL
    pt[k][j][i] = d->Vc[RHO][k][j][i]*g_isoSoundSpeed*g_isoSoundSpeed;
    #else
    #if HAVE_ENERGY 
    pt[k][j][i] = d->Vc[PRS][k][j][i];
    #endif
    #endif
  }

/* --------------------------------------------------------
   2. Track zones lying in a shock (flag_sh = 1 is zone
      lies in a shock)
   -------------------------------------------------------- */

  DOM_LOOP(k,j,i){
  
  /* -- Compute divergence of velocity -- */

    #if GEOMETRY == CARTESIAN
    DIM_EXPAND(dvx1 = (vx1[k][j][i+1] - vx1[k][j][i-1])/dx1[i];   ,
             dvx2 = (vx2[k][j+1][i] - vx2[k][j-1][i])/dx2[j];   ,
             dvx3 = (vx3[k+1][j][i] - vx3[k-1][j][i])/dx3[k];)

    divv = DIM_EXPAND(dvx1, + dvx2, + dvx3);
    #else
    DIM_EXPAND(dvx1 =   Ax1[k][j][i]*  (vx1[k][j][i+1] + vx1[k][j][i])
                    - Ax1[k][j][i-1]*(vx1[k][j][i-1] + vx1[k][j][i]);  ,

             dvx2 =   Ax2[k][j][i]*  (vx2[k][j+1][i] + vx2[k][j][i])
                    - Ax2[k][j-1][i]*(vx2[k][j-1][i] + vx2[k][j][i]);  ,

             dvx3 =   Ax3[k][j][i]*  (vx3[k+1][j][i] + vx3[k][j][i])
                    - Ax3[k-1][j][i]*(vx3[k-1][j][i] + vx3[k][j][i]))

    divv = (DIM_EXPAND(dvx1, + dvx2, + dvx3))/grid->dV[k][j][i];
    #endif

    if (divv < 0.0){
    
    /* -----------------------------------------------
        Compute undivided difference of the total
        pressure and minimum value in neighbour zones
       ----------------------------------------------- */
       
      pt_min = pt[k][j][i];
      DIM_EXPAND(pt_min1 = MIN(pt[k][j][i+1], pt[k][j][i-1]); ,
               pt_min2 = MIN(pt[k][j+1][i], pt[k][j-1][i]);  ,
               pt_min3 = MIN(pt[k+1][j][i], pt[k-1][j][i]); )

      DIM_EXPAND(pt_min = MIN(pt_min, pt_min1);  ,
               pt_min = MIN(pt_min, pt_min2);  ,
               pt_min = MIN(pt_min, pt_min3);)
      
      DIM_EXPAND(dpx1 = fabs(pt[k][j][i+1] - pt[k][j][i-1]);  ,
               dpx2 = fabs(pt[k][j+1][i] - pt[k][j-1][i]);  ,
               dpx3 = fabs(pt[k+1][j][i] - pt[k-1][j][i]);)
                
      gradp = DIM_EXPAND(dpx1, + dpx2, + dpx3);
      if (gradp > PARTICLES_LP_SHK_THRESHOLD*pt_min) {
        flag2[k][j][i] = 1;
      }
    }  /* end if (divv < 0) */
  }

/* --------------------------------------------------------
   3. Expand buffer
   -------------------------------------------------------- */

  DOM_LOOP(k,j,i){
    if (flag2[k][j][i] > 0){
      for (i1 = -nbuf; i1 <= nbuf; i1++){    
      for (j1 = -nbuf; j1 <= nbuf; j1++){
      for (k1 = -nbuf; k1 <= nbuf; k1++){
        flag_buf[k+k1][j+j1][i+i1]  = 1;
      }}}
    }    
  }
  
/* --------------------------------------------------------
   4. Parallel exchange
   -------------------------------------------------------- */
  
#ifdef PARALLEL
  MPI_Barrier(MPI_COMM_WORLD);
  Particles_LP_ExchangeFlag(flag_buf, nbuf, grid);
  MPI_Barrier(MPI_COMM_WORLD);
#endif

/* --------------------------------------------------------
   5. Fill final return array
   -------------------------------------------------------- */

  DOM_LOOP(k,j,i){
    if (flag_buf[k][j][i] > 0) flag2[k][j][i]  = 1;   
  }
}

#ifdef PARALLEL
/* ********************************************************************* */
void Particles_LP_ExchangeFlag(char ***flag, int nbuf, Grid *grid)
/*!
 * Exchange nbuf zones in the ghost zones during the
 * shock detection process.
 * Since the number of buffer zones can exceed the number of ghost zones, 
 * one needs to do this exchange.
 * If An and Dn are values in the ghost zones, the process can be
 * sketched as follows: 
 *
 * \code
 *   Rank #0        A0|B0------C0|D0
 *                           (+)^  |
 *                              |  v(+)
 *   Rank #1                   A1|B1------C1|D1
 *                                      (+)^  | 
 *                                         |  v(+)
 *   Rank #2                              A2|B2------C2|D2
 * \endcode
 * where the (+) sign means the received buffer is added to
 * pre-existing values.
 *
 * Seen from rank # 1, we have
 * - \c A1 = snd_bufL
 * - \c D1 = snd_bufR
 * - \c D0 = rcv_bufL
 * - \c A2 = rcv_bufR
 *
 * Here 'L' or 'R' refer to the processor to the left (rank #0) and to
 * the right (rank #2), respectively.
 * In 2D or 3D we loop over dimensions.
 *
 *********************************************************************** */
{
  int i, j, k, dir;
  int procL, procR;
  int ibeg, jbeg, kbeg;
  int iend, jend, kend;
  static int **neigh;
  long int countL, countR, nsndL, nsndR, nrcvL, nrcvR;
  static char  *snd_bufL, *snd_bufR;
  static char  *rcv_bufL, *rcv_bufR;
  RBox boxL, boxR;
        
/* ---------------------------------------------
   0. Allocate memory
   --------------------------------------------- */
//print (">> Particles_LP_ExchangeFlag\n");
//print ("nbuf = %d\n",nbuf);

  if (snd_bufL == NULL) {
    long size_max = nbuf;
   
    #if DIMENSIONS == 2
    int nx1 = (NX2+2*nbuf)*nbuf;
    int nx2 = (NX1+2*nbuf)*nbuf;
    size_max = MAX(nx1, nx2);
    #elif DIMENSIONS == 3
    int nx1 = (NX3+2*nbuf)*(NX2+2*nbuf)*nbuf;
    int nx2 = (NX1+2*nbuf)*(NX3+2*nbuf)*nbuf;
    int nx3 = (NX1+2*nbuf)*(NX2+2*nbuf)*nbuf;
     
    size_max  = MAX(nx1, nx2);
    size_max  = MAX(size_max, nx3);
    #endif
//print ("size_max = %d\n",size_max);
    snd_bufL = ARRAY_1D(size_max, char);
    snd_bufR = ARRAY_1D(size_max, char);
    rcv_bufL = ARRAY_1D(size_max, char);
    rcv_bufR = ARRAY_1D(size_max, char);
    neigh    = ARRAY_2D(3, 2, int);
    GetNeighbourRanks (grid, neigh);
    
//print ("size = %ld\n",size_max*sizeof(double));    
  }
  MPI_Status status;
  
//print ("Domain box = [%d, %d], [%d, %d], [%d, %d]\n",IBEG,IEND, JBEG,JEND, KBEG, KEND);
  jbeg = jend = kbeg = kend = 0;
  for (dir = 0; dir < DIMENSIONS; dir++){
//print ("  Looping on dir = %d\n",dir);

    procR = neigh[dir][1]; /* Rank of processor to the right */
    procL = neigh[dir][0]; /* Rank of processor to the left */

/* -- Define send buffer to left box -- */
    
    DIM_EXPAND(ibeg = IBEG-nbuf; iend = (dir == IDIR ? IBEG-1:IEND+nbuf);  ,
             jbeg = JBEG-nbuf; jend = (dir == JDIR ? JBEG-1:JEND+nbuf);  ,
             kbeg = KBEG-nbuf; kend = (dir == KDIR ? KBEG-1:KEND+nbuf);)
        
    RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, CENTER, &boxL);
        
//print ("  Left box = \n");
//RBoxShow(&boxL);

/* -- Define send buffer to right box -- */
            
    DIM_EXPAND(ibeg = (dir == IDIR ? IEND+1:IBEG-nbuf); iend = IEND+nbuf;  ,
             jbeg = (dir == JDIR ? JEND+1:JBEG-nbuf); jend = JEND+nbuf;  ,
             kbeg = (dir == KDIR ? KEND+1:KBEG-nbuf); kend = KEND+nbuf;)
        
    RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, CENTER, &boxR);

//print ("  Right box = \n");
//RBoxShow(&boxR);
            
/* -- Copy buffer -- */
    countL = countR = 0;
    BOX_LOOP(&boxL, k,j,i) snd_bufL[countL++] = flag[k][j][i];
    BOX_LOOP(&boxR, k,j,i) snd_bufR[countR++] = flag[k][j][i]; 

//print ("  countL, countR = %d, %d\n",countR, countL);

/* -- Send left buffer, recv right buffer -- */
        
    nsndL = nrcvL = countL;
    nsndR = nrcvR = countR;
    
    if (procL < 0){
      nsndL = 0;
      nrcvL = 0;
      procL = MPI_PROC_NULL;
    }
    
    if (procR < 0){
      nsndR = 0;
      nrcvR = 0;
      procR = MPI_PROC_NULL;
    }
    
    MPI_Sendrecv (snd_bufL, nsndL, MPI_CHAR, procL, 1,
                  rcv_bufR, nrcvR, MPI_CHAR, procR, 1, MPI_COMM_WORLD, &status);
    
    MPI_Sendrecv (snd_bufR, nsndR, MPI_CHAR, procR, 2,
                  rcv_bufL, nrcvL, MPI_CHAR, procL, 2, MPI_COMM_WORLD, &status);
    
  /* -- Add data that is received from Left buffer. -- */

    if (nrcvL > 0){
	    boxL.ibeg += (dir == IDIR ? nbuf:0); boxL.iend += (dir == IDIR ? nbuf:0);
      boxL.jbeg += (dir == JDIR ? nbuf:0); boxL.jend += (dir == JDIR ? nbuf:0);
      boxL.kbeg += (dir == KDIR ? nbuf:0); boxL.kend += (dir == KDIR ? nbuf:0);
      countL = 0;
      BOX_LOOP(&boxL, k,j,i) flag[k][j][i] += rcv_bufL[countL++];
    }
        
  /* -- Add data from the Right Recive Buffer. -- */
        
    if (nrcvR > 0){
      boxR.ibeg -= (dir == IDIR ? nbuf:0); boxR.iend -= (dir == IDIR ? nbuf:0);
      boxR.jbeg -= (dir == JDIR ? nbuf:0); boxR.jend -= (dir == JDIR ? nbuf:0);
      boxR.kbeg -= (dir == KDIR ? nbuf:0); boxR.kend -= (dir == KDIR ? nbuf:0);
      countR = 0;
      BOX_LOOP(&boxR, k,j,i) flag[k][j][i] += rcv_bufR[countR++];
    }
  }
}
#endif  /* PARALLEL */
#endif  /* PARTICLES_LP_SPECTRA == YES */
