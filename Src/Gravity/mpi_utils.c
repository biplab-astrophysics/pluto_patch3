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

typedef struct Exchange_struct_{
  MPI_Datatype type_lr[3];
  MPI_Datatype type_rl[3];

  int tag1[3];
  int tag2[3];

  int sendb1[3];
  int sendb2[3];
  int recvb1[3];
  int recvb2[3];

}Exchange_struct;

void InitEstruct(MGGrid *grid, Exchange_struct *itype, MPI_Datatype datatype)
{
  int gp = grid->gp;
  int lsize[3] = {grid->np_int[IDIR], grid->np_int[JDIR], grid->np_int[KDIR]};
  int lsize_gp[3] = {lsize[0]+2*gp, lsize[1]+2*gp, lsize[2]+2*gp};

  int count[3];
  int blocklen[3];
  int stride[3];

  int nd, nb;
  int type_size;
  MPI_Datatype ivector;

  int rank = grid->rank;

  /*Right-to-Left*/
  for (nd=0; nd<3; nd++){

    count[nd] = 1;
    blocklen[nd] = gp;
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd]   *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<3; nb++){
      count[nd] *= lsize_gp[nb];
    }
    
  }
  for (nd=0; nd<3; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }
    MPI_Type_commit(&ivector);
    itype->type_rl[nd] = ivector;
  }

  /* Left-to-Right*/
  for (nd=0; nd<3; nd++){
    count[nd] = 1;
    blocklen[nd] = gp;
    stride[nd] = lsize_gp[nd];

    for (nb=0; nb<nd; nb++){
      blocklen[nd] *= lsize_gp[nb];
      stride[nd] *= lsize_gp[nb];
    }
    for (nb=nd+1; nb<3; nb++){
      count[nd] *= lsize_gp[nb];
    }
  }
  for (nd=0; nd<3; nd++){
    if (count[nd] != 1){
      MPI_Type_vector(count[nd], blocklen[nd], stride[nd], datatype, &ivector);
    }else{
      MPI_Type_contiguous( blocklen[nd], datatype, &ivector);
    }
    MPI_Type_commit(&ivector);
    itype->type_lr[nd] = ivector;
  }

  MPI_Type_size(datatype,&type_size);

  for (nd=0; nd<3; nd++){
    itype->tag1[nd] = nd*100;
    itype->tag2[nd] = nd*100+1;

    itype->sendb1[nd] = grid->lbeg[nd];
    itype->recvb1[nd] = grid->lend[nd] + 1;

    itype->sendb2[nd] = grid->lend[nd] - gp +1;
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

void BoundaryExchange3D(MGGrid *grid, int *l_nbr, int *r_nbr, MPI_Datatype datatype, char *buf, MPI_Comm comm3d)
{

  int nx, ny, nz;
  int error=1;
  int nd, nleft, nright, tag1, tag2, sendb, recvb;
  int gp;

  int par_dim[3] = {0,0,0};

  DIM_EXPAND(par_dim[0] = grid->nproc[IDIR] > 1;  ,
             par_dim[1] = grid->nproc[JDIR] > 1;  ,
             par_dim[2] = grid->nproc[KDIR] > 1;)


  Exchange_struct estruct;
  InitEstruct(grid, &estruct, datatype);

  MPI_Datatype itype;
  MPI_Status status;
  
  for (nd=0; nd<3; nd++){
    gp = grid->gp;
    if (gp>0 && par_dim[nd] !=0){
      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_rl[nd];
      tag1 = estruct.tag1[nd];

      sendb = estruct.sendb1[nd];
      recvb = estruct.recvb1[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nleft, tag1, &buf[recvb], 1, itype, nright,tag1, comm3d, &status);

      nleft = l_nbr[nd];
      nright = r_nbr[nd];
      itype = estruct.type_lr[nd];
      tag2 = estruct.tag2[nd];

      sendb = estruct.sendb2[nd];
      recvb = estruct.recvb2[nd];

      error = MPI_Sendrecv(&buf[sendb], 1, itype, nright, tag2, &buf[recvb], 1, itype, nleft,tag2, comm3d, &status);
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  for (nd=0; nd<3; nd++){
    MPI_Type_free(&(estruct.type_rl[nd]));
    MPI_Type_free(&(estruct.type_lr[nd]));
  }
}




#endif
