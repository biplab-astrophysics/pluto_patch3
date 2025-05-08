/* ///////////////////////////////////////////////////////////////////// */
/*!
 \file
 \brief Restart the simulation using particles.nnnn.dbl file.
  
 To speed up restart, particles are read in blocks of \c nchunk
 elements.

 \authors B. Vaidya (bvaidya@unito.it)\n
          A. Mignone (mignone@to.infn.it)\n
          D. Mukherjee
 
  \date   Aug 29, 2018
 */
/* ///////////////////////////////////////////////////////////////////// */
#include <pluto.h>

#if PARTICLES == PARTICLES_LP
/* ********************************************************************* */
void Particles_Restart(Data *d, int nrestart, Grid *grid)
/*!
*  Routine for restarting from particles files.
*  
*
* \param [in]   d          Pointer to the PLUTO data structure.
* \param [in]  nrestart    number of the restart data file 
*                          given from command line
* \param [in]  grid        Pointer to the PLUTO grid structure.
************************************************************************  */
{
  int j, k, dir, np, count, nv;
  int nfields;     /* The number of structure fields to be read */
  long int np_tot; /* Total number of particles to be read */
  long int nchunk; /* Number of particles in a chunk of data */
  long int off;
  char filename[128], line[256];
  Particle p;
  double u2, gamma;
  static double **buf;
  clock_t t_rbeg, t_rend;
  FILE *fp;
  int nf, ndims = 0, n, nfiles;
  char *token, dumline[128], *saveptr;
  char A0[256], A1[256], A2[256];

  t_rbeg = clock();
  p_nparticles = 0; /* Initialize it to zero before reading particles */

/* -----------------------------------------------------
   0. Build file name and read header file 
   ----------------------------------------------------- */
     
  sprintf(filename, "particles.%04d_00.dbl",nrestart);

  p_nrestart = nrestart;
  if (prank == 0){
    fp = fopen(filename,"rb");
    if (fp == NULL){
      printLog ("! Particles_Restart(): file %s does not exist.\n",filename);
      QUIT_PLUTO(1);
    }else{
      while(fgets(line,256,fp)[0] == '#'){
        sscanf(line, "%s %s %s",A0, A1, A2);
        if (strcmp(A1, "nfiles") == 0) {
            nfiles = atoi(A2);
            break;
            }
         }
       }
    fclose(fp);
  }  
  #ifdef PARALLEL
  MPI_Bcast(&nfiles, 1, MPI_INT, 0, MPI_COMM_WORLD);
  #endif


  for (nf = 0; nf < nfiles; nf++){
    sprintf(filename, "particles.%04d_%02d.dbl",nrestart,nf);
    if (prank == 0){
    ndims = 0;
    fp = fopen(filename,"rb");
    if (fp == NULL){
      printLog ("! Particles_Restart(): file %s does not exist.\n",filename);
      QUIT_PLUTO(1);
    }else{
      while(fgets(line,256,fp)[0] == '#'){
        sscanf(line, "%s %s %s",A0, A1, A2);
        if (strcmp(A1, "nparticles")   == 0) np_tot      = atoi(A2);
        if (strcmp(A1, "nfields")      == 0) nfields     = atoi(A2);
        if (strcmp(A1, "idCounter")    == 0) p_idCounter = atoi(A2);
        if (strcmp(A1, "dt_particles") == 0) d->Dts->invDt_particles = 0.99/atof(A2);
        if (strcmp(A1, "field_dim")    == 0){
           strcpy(dumline, line);
           token = strtok_r(dumline, " ", &saveptr); /* Returns # */
           token = strtok_r(NULL,    " ", &saveptr); /* Returns "field_dim". 
                                                        Subsequent calls to strtok_r
                                                        returns ndims */
           for (n = 0; n < nfields; n++){
                token  = strtok_r(NULL, " ", &saveptr); 
                ndims += atoi(token);
           }}    
        off = ftell(fp);
      }
    }
    fclose(fp);
  } //--prank == 0

  printLog("> Restarting from Particle File : %s \n", filename);
 
#ifdef PARALLEL

/* --------------------------------------------------------
   1a. Broadcast the file offset and No. of particles 
       read from file to all processor and set view based
       on these values for parallel reading.
       The variable p_nparticles should not be set here
       but during the call to Particles_Insert().
   -------------------------------------------------------- */

  MPI_Datatype ParticleFields;
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Bcast(&off,    1, MPI_LONG_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(&np_tot, 1, MPI_LONG_INT, 0, MPI_COMM_WORLD);

  if (nf == 0){/*  Same for all files. Only set once.  */
    MPI_Bcast(&nfields,     1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ndims,       1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&p_idCounter, 1, MPI_LONG_INT, 0, MPI_COMM_WORLD);/* Note: setting p_id counter
									more than once changes 
									p_nparticles. Not sure why */
    MPI_Bcast(&(d->Dts->invDt_particles), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  }

  Particles_StructDatatype();  
  MPI_Type_contiguous(ndims, MPI_DOUBLE, &ParticleFields);
  MPI_Type_commit(&ParticleFields);

  MPI_File fres;
  MPI_Status stats;
  MPI_File_open(MPI_COMM_WORLD, filename, MPI_MODE_RDONLY, MPI_INFO_NULL, &fres); 
  MPI_File_set_view(fres, off, ParticleFields, ParticleFields, "native", MPI_INFO_NULL);
#else
  fp = fopen(filename, "rb");
  fseek(fp, off, SEEK_SET);
#endif

/* -------------------------------------------------------
   1b. Each processor reads the whole file in chunks of
       nchunk particles.
       Particles are insertted to the linked list only
       if they lie on the computational domain.
   ------------------------------------------------------- */

  nchunk = np_tot/g_nprocs;
#ifdef PARALLEL
  int pw = 1;   /* Round it to closest power of 2 */
  while (pw < nchunk) pw *= 2;
  nchunk = 4*pw;  /* Increasing the size may cause memory overflow,
                   * but gives much better performances for large number
                   * of processors.                                    */
#endif
  
  printLog("  building linked list of %d particles [nchunk = %d]\n",np_tot, nchunk);
  //if (buf == NULL) buf = ARRAY_2D(nchunk, ndims, double); 
   buf = ARRAY_2D(nchunk, ndims, double); 

  for (count = 1; count <= np_tot; count += nchunk){
    np = nchunk;  /* Number of particles to be read */
    if ( (count + nchunk) > np_tot) np = np_tot - count + 1;
    #ifdef PARALLEL
    MPI_File_read_all(fres, buf[0], np, ParticleFields, MPI_STATUS_IGNORE);
    #else
    fread(buf[0], sizeof(double), np*ndims, fp);
    #endif
      
  /* ------------------------------------------------------
     1c. Map array elements to structure members.
         Fields are assigned in the same order they're
         written (see the field name order in
         Particles_SetOuput).
         Since restart is done from .dbl files, we recommend
         the fields and their order is not modified.
     ------------------------------------------------------ */

    for (j = 0; j < np; j++){
      k = 0;
     
      #if PARTICLES == PARTICLES_LP
      p.id          = buf[j][k++];
      p.coord[IDIR] = buf[j][k++];
      p.coord[JDIR] = buf[j][k++];
      p.coord[KDIR] = buf[j][k++];
      p.speed[IDIR] = buf[j][k++];
      p.speed[JDIR] = buf[j][k++];
      p.speed[KDIR] = buf[j][k++];
      p.tinj        = buf[j][k++];
      for (nv = 0; nv < PARTICLES_LP_NCOLORS; nv++) p.color[nv] = buf[j][k++];
      #if PARTICLES_LP_SPECTRA == YES
      p.density     = buf[j][k++];
      p.nmicro      = buf[j][k++];
      p.cmp_ratio   = buf[j][k++];
      p.shkflag     = buf[j][k++];
      p.shk_gradp   = buf[j][k++];
      p.cr          = buf[j][k++];
      for (nv = 0; nv < NFLX; nv++) p.Vshk_upst[nv] = buf[j][k++];
      for (nv = 0; nv < NFLX; nv++) p.Vshk_dnst[nv] = buf[j][k++];
      for(nv = 0; nv <= PARTICLES_LP_NEBINS; nv++) {
        p.eng[nv] = buf[j][k++];
      }
      for(nv = 0; nv < PARTICLES_LP_NEBINS; nv++) {
        p.chi[nv] = buf[j][k++];
      }
      #endif
      #endif
 
      Particles_Insert (&p, d, PARTICLES_RESTART, grid);
    } /* End loop on particles */ 

 
  } /* End Loop on chunks */

#ifdef PARALLEL
  MPI_File_close(&fres);
#else
  fclose(fp);
#endif

  FreeArray2D((void **) buf);
  }//---nf

 #if PARTICLES_LP_SPECTRA == YES 
  particleNode *CurNode = d->PHead;
  Particle *pl;
  particleProbe probe;
  PARTICLES_LOOP(CurNode, d->PHead){
    pl = &(CurNode->p);
    Particles_LP_FixValue(pl, &probe, d, grid);
    //Particles_Display(&p);
  }
  #endif
  

  t_rend = clock();

  printLog("  restart took: %f (s)\n",((double)(t_rend - t_rbeg)/CLOCKS_PER_SEC));

}
#endif /* PARTICLES == PARTICLES_LP */
