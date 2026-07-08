/* ////////////////////////////////////////////// */
/*!
  \file
  \brief MPI functions for parallel communications at different levels of multigrid solver.

  \authors A. Mandal
  \date    December, 2022

*/
/* //////////////////////////////////////////// */

#include "pluto.h"

#ifdef PARALLEL

#if GEOMETRY != CARTESIAN
MPI_Datatype MPI_FFTW_COMPLEX;

/* *************************************************************** */
void Init_MPI_FFTW_COMPLEX_type(void)
/*!
 ***************************************************************** */
{
  MPI_Type_contiguous(2, MPI_DOUBLE, &MPI_FFTW_COMPLEX);
  MPI_Type_commit(&MPI_FFTW_COMPLEX);
}

/* *************************************************************** */
void Free_MPI_FFTW_COMPLEX_type(void)
/*!
 ***************************************************************** */
{
  MPI_Type_free(&MPI_FFTW_COMPLEX);
}
#endif

#if GEOMETRY == POLAR
/* *************************************************************** */
void CreateSwappedCommunicator(int *dims, int *periods,
                               MPI_Comm old_comm, MPI_Comm *new_comm)
/*!
 ***************************************************************** */
{
  MPI_Cart_create(old_comm, 3, dims, periods, 0, new_comm);
}
#endif


/* *************************************************************** */
void InitXchg(MGGrid *grid, Xchg *itype, MPI_Datatype datatype, int ndim)
/*!
 ***************************************************************** */
{
  int nd, nb;

  int *gp = grid->ngh;
  int lsize[3], lsize_gp[3];

  for (nd = 0; nd<ndim; nd++){
    lsize[nd] = grid->np_int[nd];
    lsize_gp[nd] = lsize[nd] + 2*gp[nd];
  }

  int count[3];
  int blocklen[3];
  int stride[3];

  int type_size;
  MPI_Datatype ivector;

  int rank = grid->rank;

  //Right-to-Left
  for (nd=0; nd<ndim; nd++){
    count[nd] = 1;
    blocklen[nd] = gp[nd];
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd]   *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<ndim; nb++){
      count[nd] *= lsize_gp[nb];
    }
  }

  for (nd=0; nd<ndim; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }

    MPI_Type_commit(&ivector);
    itype->type_rl[nd] = ivector;
  }

  // Left-to-Right
  for (nd=0; nd<ndim; nd++){
    count[nd] = 1;
    blocklen[nd] = gp[nd];
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd] *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<ndim; nb++){
      count[nd] *= lsize_gp[nb];
    }
  }
  for (nd=0; nd<ndim; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }
    MPI_Type_commit(&ivector);
    itype->type_lr[nd] = ivector;
  }

  MPI_Type_size(datatype,&type_size);

  for (nd=0; nd<ndim; nd++){
    itype->tag1[nd] = nd*10 + 0;
    itype->tag2[nd] = nd*10 + 1;

    itype->sendb1[nd] = grid->lbeg[nd];
    itype->recvb1[nd] = grid->lend[nd] + 1;

    itype->sendb2[nd] = grid->lend[nd] - gp[nd] +1;
    itype->recvb2[nd] = 0;

    for (nb=0; nb<nd; nb++){
      itype->sendb1[nd] *= lsize_gp[nb];
      itype->recvb1[nd] *= lsize_gp[nb];
      itype->sendb2[nd] *= lsize_gp[nb];
      itype->recvb2[nd] *= lsize_gp[nb];
    }
    itype->sendb1[nd] *= type_size;
    itype->recvb1[nd] *= type_size;
    itype->sendb2[nd] *= type_size;
    itype->recvb2[nd] *= type_size;
  }
}

/* *************************************************************** */
void BExchange3D(char *buf, MPI_Datatype datatype, MGGrid *grid)
/*!
 ***************************************************************** */
{

  int nx, ny, nz;
  int error=1;
  int nd, nleft, nright, tag1, tag2, sendb, recvb;
  int *gp;
  int *l_nbr = grid->l_nbr;
  int *r_nbr = grid->r_nbr;
  MPI_Comm comm = grid->comm;

  int par_dim[3] = {0,0,0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
             par_dim[1] = grid->nproc[JDIR] > 1;  ,
             par_dim[2] = grid->nproc[KDIR] > 1;)

  Xchg estruct;
  InitXchg(grid, &estruct, datatype, 3);

  MPI_Datatype itype;
  MPI_Status status;
  
  gp = grid->ngh;
  for (nd=0; nd<3; nd++){
    if (gp[nd]>0 && par_dim[nd] !=0){
      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_rl[nd];
      tag1 = estruct.tag1[nd];

      sendb = estruct.sendb1[nd];
      recvb = estruct.recvb1[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nleft, tag1,
                           &buf[recvb], 1, itype, nright,tag1, comm, &status);

      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_lr[nd];
      tag2 = estruct.tag2[nd];

      sendb = estruct.sendb2[nd];
      recvb = estruct.recvb2[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nright, tag2,
                           &buf[recvb], 1, itype, nleft,tag2, comm, &status);
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  for (nd=0; nd<3; nd++){
    MPI_Type_free(&(estruct.type_rl[nd]));
    MPI_Type_free(&(estruct.type_lr[nd]));
  }
}

/* *************************************************************** */
void BExchange3DNB(char *buf, MPI_Datatype datatype, MGGrid *grid,
                   MPI_Request *request, int tag)
/*!
 ***************************************************************** */
{
  int nx, ny, nz;
  int error = 1;
  int ndim  = 3;
  int gp, nd, nleft, nright, tag1, tag2, sendb, recvb;
  int *l_nbr = grid->l_nbr;
  int *r_nbr = grid->r_nbr;
  int level  = grid->level;

  Xchg estruct;
  if (datatype == MPI_DOUBLE){
    estruct = grid->double_estruct3d;
  }else if (datatype == MPI_INT){
    estruct = grid->int_estruct3d;
  }
  #if GEOMETRY != CARTESIAN
  else if (datatype == MPI_FFTW_COMPLEX){
    estruct = grid->complex_estruct3d;
  }
  #endif

  MPI_Datatype itype;
  MPI_Comm comm = grid->comm;

  MPI_Status status[4*ndim];
  
  int nreq=0;
  for (nd = 0; nd<ndim; nd++){
    gp = grid->ngh[nd];
    if (gp > 0){
      itype = estruct.type_rl[nd];
      tag1  = (level+1)*1000000 + tag + estruct.tag1[nd];
      tag2  = (level+1)*1000000 + tag + estruct.tag2[nd];

      MPI_Irecv(&buf[estruct.recvb1[nd]], 1, itype,
                r_nbr[nd], tag1, comm,
                &request[nreq++]);

      // 2. Send to left neighbor (RL direction)
      MPI_Isend(&buf[estruct.sendb1[nd]], 1, itype,
                l_nbr[nd], tag1, comm,
                &request[nreq++]);

      // 3. Post recv from left neighbor (LR direction)
      itype = estruct.type_lr[nd];

      MPI_Irecv(&buf[estruct.recvb2[nd]], 1, itype,
                l_nbr[nd], tag2, comm,
                &request[nreq++]);

      // 4. Send to right neighbor (LR direction)
      MPI_Isend(&buf[estruct.sendb2[nd]], 1, itype,
                r_nbr[nd], tag2, comm,
                &request[nreq++]);
    }
  }
}

/* *************************************************************** */
void BExchange2D(char *buf, MPI_Datatype datatype, MGGrid *grid)
/*!
 ***************************************************************** */
{

  int nx, ny;
  int error=1;
  int nd, nleft, nright, tag1, tag2, sendb, recvb;
  int gp;
  int ndim = 2;

  int par_dim[3] = {0,0,0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
             par_dim[1] = grid->nproc[JDIR] > 1;  ,
             par_dim[2] = grid->nproc[KDIR] > 1;)

  Xchg estruct;
  InitXchg(grid, &estruct, datatype, 2);

  MPI_Datatype itype;
  MPI_Status status;
  MPI_Comm comm = grid->comm;

  int *l_nbr = grid->l_nbr;
  int *r_nbr = grid->r_nbr;

  for (nd=0; nd<ndim; nd++){
    gp = grid->ngh[nd];
    if (gp > 0 && par_dim[nd] !=0){
      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_rl[nd];
      tag1 = estruct.tag1[nd];

      sendb = estruct.sendb1[nd];
      recvb = estruct.recvb1[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nleft, tag1,
                           &buf[recvb], 1, itype, nright,tag1, comm, &status);

      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_lr[nd];
      tag2 = estruct.tag2[nd];

      sendb = estruct.sendb2[nd];
      recvb = estruct.recvb2[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nright, tag2,
                           &buf[recvb], 1, itype, nleft,tag2, comm, &status);
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  for (nd=0; nd<ndim; nd++){
    MPI_Type_free(&(estruct.type_rl[nd]));
    MPI_Type_free(&(estruct.type_lr[nd]));
  }
}

/* *************************************************************** */
void BExchange2DNB(char *buf, MPI_Datatype datatype, MGGrid *grid,
                   MPI_Request *request, int tag)
/*!
 ***************************************************************** */
{
  int nx, ny, nz;
  int error = 1;
  int ndim  = 2;
  int gp, nd, nleft, nright, tag1, tag2, sendb, recvb;
  int *l_nbr = grid->l_nbr;
  int *r_nbr = grid->r_nbr;
  int level  = grid->level;

  Xchg estruct;
  if (datatype == MPI_DOUBLE){
    estruct = grid->double_estruct2d;
  }else if (datatype == MPI_INT){
    estruct = grid->int_estruct2d;
  }
  #if GEOMETRY != CARTESIAN
  else if (datatype == MPI_FFTW_COMPLEX){
    estruct = grid->complex_estruct2d;
  }
  #endif

  MPI_Datatype itype;
  MPI_Comm comm = grid->comm;

  MPI_Status status[4*ndim];
  
  int nreq = 0;
  for (nd = 0; nd<ndim; nd++){
    gp = grid->ngh[nd];
    if (gp > 0){
      itype = estruct.type_rl[nd];
      tag1  = (level+1)*1000000 + tag + estruct.tag1[nd];
      tag2  = (level+1)*1000000 + tag + estruct.tag2[nd];

      MPI_Irecv(&buf[estruct.recvb1[nd]], 1, itype,
                r_nbr[nd], tag1, comm,
                &request[nreq++]);

      // 2. Send to left neighbor (RL direction)
      MPI_Isend(&buf[estruct.sendb1[nd]], 1, itype,
                l_nbr[nd], tag1, comm,
                &request[nreq++]);

      // 3. Post recv from left neighbor (LR direction)
      itype = estruct.type_lr[nd];

      MPI_Irecv(&buf[estruct.recvb2[nd]], 1, itype,
                l_nbr[nd], tag2, comm,
                &request[nreq++]);

      // 4. Send to right neighbor (LR direction)
      MPI_Isend(&buf[estruct.sendb2[nd]], 1, itype,
                r_nbr[nd], tag2, comm,
                &request[nreq++]);
    }
  }
}


/* *************************************************************** */
void CoordinateExchange(MGGrid *grid, double **buf)
/*!
 ***************************************************************** */
{
  int idim;

  int *beg   = grid->lbeg;
  int *end   = grid->lend;
  int *ngh   = grid->ngh;
  int *lneib = grid->l_nbr;
  int *rneib = grid->r_nbr;

  MPI_Comm comm = grid->comm;

  int left, right;
  int tag1,  tag2;
  MPI_Status status;

  for (idim=0; idim<DIMENSIONS; idim++){
    left  = lneib[idim];
    right = rneib[idim];


    tag1 = (idim+1)*100;
    tag2 = (idim+1)*100 + 1;

    MPI_Sendrecv(&(buf[idim][beg[idim]]), ngh[idim], MPI_DOUBLE, left, tag1,
                 &(buf[idim][end[idim]+1]), ngh[idim], MPI_DOUBLE, right, tag1, comm, &status);

    MPI_Sendrecv(&(buf[idim][end[idim]-ngh[idim]+1]), ngh[idim], MPI_DOUBLE, right, tag2,
                 &(buf[idim][0]), ngh[idim], MPI_DOUBLE, left, tag2, comm, &status);
  }
}


#endif
