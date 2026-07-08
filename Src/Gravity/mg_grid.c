#include "pluto.h"

static void CheckPolarGrid(MGGrid *);

/* *************************************************************** */
void MakeMGGrids(MGGrid **grids, int mg_nlevel, Grid *grd)
/*!
 ***************************************************************** */
{
#if GEOMETRY == POLAR
  MakeMGGridsPolar(grids, mg_nlevel, grd);
  return;
#endif

  int i, j, k, l, idim;
  int rank;
  int gp, ngh;
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  double *xl, *xr, *dx, *x, *dxp, *dxm;
  int ibeg, iend, ibeg_glob, iend_glob;
  int jbeg, jend;
  double alpha, xL, xR, t0, t1, tl, tr, dt;
  double tle, tre, tlb, trb, t0e, t1e, t0b, t1b;
  double xLL, xRR;

  gp = MAX(grd->nghost[0],MAX(grd->nghost[1],grd->nghost[2]));

  int uniform = 1;
  double eps = 1e-3;
  int full_domain = ((grd->xl_glob[JDIR][grd->gbeg[JDIR]] <= 0. + eps) &&
                     (grd->xr_glob[JDIR][grd->gend[JDIR]] >= CONST_PI - eps));


  for (l=0; l<mg_nlevel; l++){
    grids[l]->level = l;
    for (idim=0; idim<3; idim++){
      grids[l]->lbound[idim] = grd->lbound[idim];
      grids[l]->rbound[idim] = grd->rbound[idim];
      grids[l]->nproc[idim]  = grd->nproc[idim];
      grids[l]->coord[idim]  = grd->rank_coord[idim];
      grids[l]->ngh[idim]    = grd->nghost[idim];
      grids[l]->type[idim]   = RuntimeGet()->patch_type[idim][1];

      grids[l]->xl_glob[idim] = NULL;
      grids[l]->xr_glob[idim] = NULL;
      grids[l]->dx_glob[idim] = NULL;
      grids[l]->x_glob[idim] = NULL;

      #ifdef PARALLEL
        grids[l]->rank = prank;

        AL_Get_comm(SZ, &(grids[l]->comm));
        AL_Get_cart_comm(SZ, &(grids[l]->cartcomm));

        grids[l]->l_nbr = ARRAY_1D(3, int);
        grids[l]->r_nbr = ARRAY_1D(3, int);

        AL_Get_nleft(SZ, grids[l]->l_nbr);
        AL_Get_nright(SZ, grids[l]->r_nbr);
      #endif

      uniform *= grd->uniform[idim] == 1 ? 1 : 0;
    }
    grids[l]->uniform = uniform;

    #if GEOMETRY == SPHERICAL
    grids[l]->full_domain = full_domain;
    #endif
    grids[l]->gp = gp;

    dlmin_loc = 1.e99;
    if (l==0){
      for (idim=0; idim<3; idim++){
        ngh = grids[l]->ngh[idim];

        grids[l]->np_int_glob[idim] = grd->np_int_glob[idim];
        grids[l]->np_tot_glob[idim] = grids[l]->np_int_glob[idim] + 2*ngh;

        grids[l]->np_int[idim]  = grd->np_int[idim];
        grids[l]->np_tot[idim]  = grids[l]->np_int[idim] + 2*ngh;

        ibeg = grids[l]->lbeg[idim]    = ngh;
        iend = grids[l]->lend[idim]    = ngh + grids[l]->np_int[idim] - 1;

        grids[l]->x[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xl[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xr[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dx[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);

        xl = grids[l]->xl[idim];
        xr = grids[l]->xr[idim];
        x  = grids[l]->x[idim];
        dx = grids[l]->dx[idim];

        // copy only the inter points, the boundary points will be calculated
        for (i=ibeg; i<=iend; i++){
          xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
          xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
          dx[i] = xr[i] - xl[i];
        }
      }
    }else{
      for (idim=0; idim<3; idim ++){
        ngh = grids[l]->ngh[idim];
        #if GEOMETRY == CARTESIAN
        grids[l]->np_int_glob[idim] = (grids[l-1]->np_int_glob[idim])/2;
        grids[l]->np_int[idim] = (grids[l-1]->np_int[idim])/2;
        #elif GEOMETRY == SPHERICAL
        if (idim != KDIR){
          grids[l]->np_int_glob[idim] = (grids[l-1]->np_int_glob[idim])/2;
          grids[l]->np_int[idim] = (grids[l-1]->np_int[idim])/2;
        }else{
          grids[l]->np_int_glob[idim] = grids[l-1]->np_int_glob[idim];
          grids[l]->np_int[idim] = grids[l-1]->np_int[idim];
        }
        #endif

        grids[l]->np_tot_glob[idim] = grids[l]->np_int_glob[idim] + 2*ngh;
        grids[l]->np_tot[idim] = grids[l]->np_int[idim] + 2*ngh;

        ibeg = grids[l]->lbeg[idim]    = ngh;
        iend = grids[l]->lend[idim]    = ngh + grids[l]->np_int[idim] - 1;

        grids[l]->x[idim]   = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xl[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xr[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dx[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);

        int fi = grids[l-1]->lbeg[idim];
        for (i=grids[l]->lbeg[idim]; i<= grids[l]->lend[idim]; i++){
          grids[l]->xl[idim][i] = grids[l-1]->xl[idim][fi];
          grids[l]->xr[idim][i] = grids[l-1]->xr[idim][fi+1];
          grids[l]->dx[idim][i] = grids[l]->xr[idim][i] - grids[l]->xl[idim][i];
          fi +=2 ;
        }
      }
    }

    // now boundary points
    for (idim=0; idim<3; idim++){
      ngh = grids[l]->ngh[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];
      dx  = grids[l]->dx[idim];

      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];

      if (grids[l]->lbound[idim] != 0){
        #if GEOMETRY == CARTESIAN
        for (i=0; i<ngh; i++){
          dx[i] = dx[ibeg];
          xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
          xr[i] = xl[i] + dx[ibeg];
        }
        #elif GEOMETRY == SPHERICAL
        if (grids[l]->type[idim] == LOGARITHMIC_INC_GRID ||
            grids[l]->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
            xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }

        }else if(grids[l]->type[idim] == UNIFORM_GRID){
          for (i=0; i<ngh; i++){
            dx[i] = dx[ibeg];
            xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
            xr[i] = xl[i] + dx[ibeg];
          }

        }else if (grids[l]->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[idim];
          xR = g_domEnd[idim];

          t0 = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;
          for (i=0; i<ngh; i++){
            tl -= dt;
            tr -= dt;
            xl[ibeg-i-1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[ibeg-i-1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }
        }
        #endif
      }

      if (grids[l]->rbound[idim] != 0){
        #if GEOMETRY == CARTESIAN
        for (i=0; i<ngh; i++){
          dx[iend+i+1] = dx[iend];
          xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
          xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
        }
        #elif GEOMETRY == SPHERICAL
        if (grids[l]->type[idim] == LOGARITHMIC_INC_GRID ||
            grids[l]->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
            xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }

        }else if (grids[l]->type[idim] == UNIFORM_GRID){
          for (i=0; i<ngh; i++){
            dx[iend+i+1] = dx[iend];
            xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
            xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
          }

        }else if (grids[l]->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[idim];
          xR = g_domEnd[idim];

          t0 = ComputeLogSym_t(xl[iend], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[iend], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;
          for (i=0; i<ngh; i++){
            tl += dt;
            tr += dt;
            xl[iend+i+1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[iend+i+1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }
        }
        #endif
      }
    }
    #ifdef PARALLEL
    CoordinateExchange(grids[l], grids[l]->xl);
    CoordinateExchange(grids[l], grids[l]->xr);
    CoordinateExchange(grids[l], grids[l]->dx);
    #endif

    dlmin_loc = 1e99;
    for (idim=0; idim<3; idim++){
      // Now calculate the cell centers
      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];
      ngh  = grids[l]->ngh[idim];

      x   = grids[l]->x[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];

      #if GEOMETRY == CARTESIAN
      for (i=0; i<grids[l]->np_tot[idim]; i++){
        x[i] = 0.5*(xl[i] + xr[i]);
      }
      #elif GEOMETRY == SPHERICAL
      if (idim == IDIR){
        for (i = ibeg-ngh; i <= iend+ngh; i++){
          x[i] = (3./4.)*(POW4(xr[i]) - POW4(xl[i]))/(POW3(xr[i]) - POW3(xl[i]));
        }
      }else if (idim == JDIR){
        for (i = ibeg-ngh; i <= iend+ngh; i++){
          xLL = xl[i];
          xRR = xr[i];
          x[i] = (sin(xRR) - sin(xLL) + xLL*cos(xLL) - xRR*cos(xRR))/(cos(xLL) - cos(xRR));
        }
      }else{
        for (i = ibeg-ngh; i <= iend+ngh; i++){
          x[i] = 0.5*(xl[i] + xr[i]);
        }
      }
      #endif

      dxmin_loc = 1e99;
      /* if not uniform then calculate the forward and backward difference */
      if (!grids[l]->uniform || GEOMETRY != CARTESIAN){
        grids[l]->dxp[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dxm[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);

        for (i=ibeg; i<= iend; i++){
          grids[l]->dxp[idim][i] = x[i+1] - x[i];
          grids[l]->dxm[idim][i] = x[i] - x[i-1];

          dxmin_loc = MIN(dxmin_loc,MIN(grids[l]->dxp[idim][i],grids[l]->dxm[idim][i]));
        }

        dxmin_glob = dxmin_loc;
        #ifdef PARALLEL
        MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        #endif
        grids[l]->dxmin[idim] = dxmin_glob;
        dlmin_loc = MIN(dlmin_loc, dxmin_glob);
      }

      dlmin_glob = dlmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grids[l]->dlmin = dlmin_glob;

    }

    // calculate volume
    grids[l]->dV = ARRAY_3D(grids[l]->np_tot[KDIR],
                           grids[l]->np_tot[JDIR],
                           grids[l]->np_tot[IDIR], double);

    double x1L, x2L, x1R, x2R;
    double *dx1 = grids[l]->dx[IDIR];
    double *dx2 = grids[l]->dx[JDIR];
    double *x1  = grids[l]->x[IDIR];

    for (k=0; k<grids[l]->np_tot[KDIR]; k++){
      for (j=0; j<grids[l]->np_tot[JDIR]; j++){
        for (i=0; i<grids[l]->np_tot[IDIR]; i++){
          x1L = grids[l]->xl[IDIR][i];
          x1R = grids[l]->xr[IDIR][i];
          x2L = grids[l]->xl[JDIR][j];
          x2R = grids[l]->xr[JDIR][j];
          #if GEOMETRY == CARTESIAN
          grids[l]->dV[k][j][i] = grids[l]->dx[IDIR][i]*
                                  grids[l]->dx[JDIR][j]*
                                  grids[l]->dx[KDIR][k];
          #elif GEOMETRY == SPHERICAL
          #if DIMENSIONS == 2
          grids[l]->dV[k][j][i] = (1./3.)*(POW3(x1R) - POW3(x1L))*
                                  fabs(cos(x2L) - cos(x2R))*2.0*CONST_PI;
          #elif DIMENSIONS == 3
          grids[l]->dV[k][j][i] = (1./3.)*(POW3(x1R) - POW3(x1L))*
                                          fabs(cos(x2L) - cos(x2R))*
                                          fabs(grids[l]->dx[KDIR][k]);
          #endif
          #endif
        }
      }
    }
    
    double max_aspect = 0.;
    double min_aspect = 1e30;
    
    #if GEOMETRY == SPHERICAL
    ibeg = grids[l]->lbeg[IDIR]; iend = grids[l]->lend[IDIR];
    jbeg = grids[l]->lbeg[JDIR]; jend = grids[l]->lend[JDIR];
    
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        min_aspect = MIN(min_aspect, fabs(x1[i]*dx2[j]/dx1[i]));
        max_aspect = MAX(max_aspect, fabs(x1[i]*dx2[j]/dx1[i]));        
      }
    }
    
    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &min_aspect, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &max_aspect, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    #endif
    
    grids[l]->min_aspect = min_aspect;
    grids[l]->max_aspect = max_aspect;
    #endif
    


    // Now geometric factor for spherical grid
    #if GEOMETRY == SPHERICAL
    // initialize geometric coefficients
    grids[l]->Ri     = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->Sj     = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    grids[l]->rp_fac = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->rm_fac = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->tp_fac = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    grids[l]->tm_fac = ARRAY_1D(grids[l]->np_tot[JDIR], double);

    // radial coefficients
    xl  = grids[l]->xl[IDIR];
    xr  = grids[l]->xr[IDIR];
    x   = grids[l]->x[IDIR];
    dxp = grids[l]->dxp[IDIR];
    dxm = grids[l]->dxm[IDIR];

    double r_coff, t_coff;

    for (i=grids[l]->lbeg[IDIR]; i<=grids[l]->lend[IDIR]; i++){
      r_coff              = 3./(POW3(xr[i]) - POW3(xl[i]));
      grids[l]->Ri[i]     = (3./2.)*(POW2(xr[i]) - POW2(xl[i]))/((POW3(xr[i]) - POW3(xl[i]))*x[i]);
      grids[l]->rp_fac[i] = r_coff*POW2(xr[i])/dxp[i];
      grids[l]->rm_fac[i] = r_coff*POW2(xl[i])/dxm[i];
    }

    // polar coeeficients
    xl = grids[l]->xl[JDIR];
    xr = grids[l]->xr[JDIR];
    x  = grids[l]->x[JDIR];
    dxp = grids[l]->dxp[JDIR];
    dxm = grids[l]->dxm[JDIR];

    for (j=grids[l]->lbeg[JDIR]; j<=grids[l]->lend[JDIR]; j++){
      t_coff              = 1./(cos(xl[j]) - cos(xr[j]));
      grids[l]->Sj[j]     = grids[l]->dx[JDIR][j]/(sin(x[j])*(cos(xl[j]) - cos(xr[j])));
      grids[l]->tp_fac[j] = t_coff*sin(xr[j])/dxp[j];
      grids[l]->tm_fac[j] = t_coff*sin(xl[j])/dxm[j];
    }

    #endif

    #ifdef PARALLEL
    // Split the cartesian communicator to row and column
    // coummunicator. (Used for tridiagonal solver)
    MPI_Comm_split(grids[l]->comm, grids[l]->coord[JDIR],
                   grids[l]->coord[IDIR], &(grids[l]->row_comm));

    MPI_Comm_split(grids[l]->comm, grids[l]->coord[IDIR],
                   grids[l]->coord[JDIR], &(grids[l]->col_comm));

    MPI_Comm_rank(grids[l]->row_comm, &(grids[l]->row_rank));
    MPI_Comm_rank(grids[l]->col_comm, &(grids[l]->col_rank));

    MPI_Comm_size(grids[l]->row_comm, &(grids[l]->row_nproc));
    MPI_Comm_size(grids[l]->col_comm, &(grids[l]->col_nproc));

    grids[l]->lneib_row = (grids[l]->row_rank - 1 < 0 || 
                           grids[l]->row_rank - 1 > grids[l]->row_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->row_rank - 1;

    grids[l]->rneib_row = (grids[l]->row_rank + 1 < 0 || 
                           grids[l]->row_rank + 1 > grids[l]->row_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->row_rank + 1;

    grids[l]->lneib_col = (grids[l]->col_rank - 1 < 0 || 
                           grids[l]->col_rank - 1 > grids[l]->col_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->col_rank - 1;

    grids[l]->rneib_col = (grids[l]->col_rank + 1 < 0 || 
                           grids[l]->col_rank + 1 > grids[l]->col_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->col_rank + 1;

    #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    int left_rank, right_rank;
    int left_coord[3], right_coord[3];

    for (idim=0; idim<3; idim++){
      if (grids[l]->lbound[idim] != 0){
        for (j=0; j<3; j++){
          left_coord[j] = grids[l]->coord[j];
        }
        left_coord[idim] = grids[l]->nproc[idim]-1;

        MPI_Cart_rank(grids[l]->cartcomm, left_coord, &left_rank);
        grids[l]->l_nbr[idim] = left_rank;
      }

      if (grids[l]->rbound[idim] != 0){
        for (j=0; j<3; j++){
          right_coord[j] = grids[l]->coord[j];
        }
        right_coord[idim] = 0;

        MPI_Cart_rank(grids[l]->cartcomm, right_coord, &right_rank);
        grids[l]->r_nbr[idim] = right_rank;
      }
    }
    #endif

    #if (GRAV_BOUNDARY == GRAV_ISOLATED)
    for (idim=0; idim<3; idim++){
      if (grids[l]->coord[idim] == 0){
        grids[l]->l_nbr[idim] = MPI_PROC_NULL;
      }
      if (grids[l]->coord[idim] == grids[l]->nproc[idim] -1){
        grids[l]->r_nbr[idim] = MPI_PROC_NULL;
      }
    }
    #endif

    // Initialize structure for boundary exchange
    InitXchg(grids[l], &(grids[l]->int_estruct2d),    MPI_INT, 2);
    InitXchg(grids[l], &(grids[l]->int_estruct3d),    MPI_INT, 3);
    InitXchg(grids[l], &(grids[l]->double_estruct2d), MPI_DOUBLE, 2);
    InitXchg(grids[l], &(grids[l]->double_estruct3d), MPI_DOUBLE, 3);
    
    #if GEOMETRY == SPHERICAL
      InitXchg(grids[l], &(grids[l]->complex_estruct2d), MPI_FFTW_COMPLEX, 2);
      InitXchg(grids[l], &(grids[l]->complex_estruct3d), MPI_FFTW_COMPLEX, 3);
    #endif
    #endif

    for (idim=0; idim<3; idim++){
      grids[l]->dxbeg_root[idim] = grids[0]->dx[idim][grids[0]->lbeg[idim]-1];
      grids[l]->dxend_root[idim] = grids[0]->dx[idim][grids[0]->lend[idim]+1];

      grids[l]->xcbeg_root[idim] = grids[0]->x[idim][grids[0]->lbeg[idim]-1];
      grids[l]->xcend_root[idim] = grids[0]->x[idim][grids[0]->lend[idim]+1];
    }

    #if GEOMETRY == SPHERICAL
    grids[l]->active = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, int);
    grids[l]->active_modes = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, int);

    grids[l]->a1 = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->c1 = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->b1 = ARRAY_3D(grids[l]->np_int_glob[KDIR]/2 + 1,
                            grids[l]->np_tot[JDIR],
                            grids[l]->np_tot[IDIR], double);

    grids[l]->a2 = ARRAY_2D(grids[l]->np_tot[IDIR],
                            grids[l]->np_tot[JDIR], double);
    grids[l]->c2 = ARRAY_2D(grids[l]->np_tot[IDIR],
                            grids[l]->np_tot[JDIR], double);
    grids[l]->b2 = ARRAY_3D(grids[l]->np_int_glob[KDIR]/2 + 1,
                            grids[l]->np_tot[IDIR],
                            grids[l]->np_tot[JDIR], double);

    grids[l]->omegaSOR_x1 = ARRAY_2D(grids[l]->np_int_glob[KDIR]/2 + 1,
                                    grids[l]->np_tot[JDIR], double);
    grids[l]->omegaSOR_x2 = ARRAY_2D(grids[l]->np_int_glob[KDIR]/2 + 1,
                                    grids[l]->np_tot[IDIR], double);

    CalculateMGOmegaSORSph(grids[l]);

    grids[l]->omegaSOR_glob = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, double);
    CalculateMGOmegaGlobalSph(grids[l]);

    #endif
  }
}


/* *************************************************************** */
void MakeSingleGrid(MGGrid *grid, Grid *grd)
/*!
 ***************************************************************** */
{
#if GEOMETRY == POLAR
  MakeSingleGridPolar(grid, grd);
  return;
#endif

  int i, j, k, idim;
  int rank;
  int gp = MAX(MAX(grd->nghost[0], grd->nghost[1]),grd->nghost[2]);
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  int ngh;
  double *xl, *xr, *x, *dx, *dxp, *dxm;
  int ibeg, iend, ibeg_glob, iend_glob;
  int jbeg, jend;
  double alpha, xL, xR, t0, t1, tl, tr, dt;
  double tle, tre, tlb, trb, t0e, t1e, t0b, t1b;
  double xLL, xRR;

  grid->gp = gp;

  dlmin_loc = 1e99;

  int uniform = 1;
  for (idim=0; idim<3; idim++){
    uniform *= grd->uniform[idim] == 1 ? 1:0;
  }
  grid->uniform = uniform;

  double eps = 1e-3;
  int full_domain = ((grd->xl_glob[JDIR][grd->gbeg[JDIR]] <= 0. + eps) &&
                     (grd->xr_glob[JDIR][grd->gend[JDIR]] >= CONST_PI - eps));
  #if GEOMETRY == SPHERICAL
    grid->full_domain = full_domain;
  #endif

  for (idim=0; idim<3; idim++){
    grid->lbound[idim] = grd->lbound[idim];
    grid->rbound[idim] = grd->rbound[idim];
    grid->nproc[idim]  = grd->nproc[idim];
    grid->coord[idim]  = grd->rank_coord[idim];

    grid->type[idim] = RuntimeGet()->patch_type[idim][1];

    #ifdef PARALLEL
    grid->rank = prank;

    AL_Get_comm(SZ, &(grid->comm));
    AL_Get_cart_comm(SZ, &(grid->cartcomm));

    grid->l_nbr = ARRAY_1D(3, int);
    grid->r_nbr = ARRAY_1D(3, int);

    AL_Get_nleft(SZ, grid->l_nbr);
    AL_Get_nright(SZ, grid->r_nbr);
    #endif
  }

  for (idim=0; idim<3; idim++){
    ngh = grid->ngh[idim] = grd->nghost[idim];

    grid->np_int_glob[idim] = grd->np_int_glob[idim];
    grid->np_tot_glob[idim] = grid->np_int_glob[idim] + 2*ngh;

    grid->np_int[idim]    = grd->np_int[idim];
    grid->np_tot[idim]    = grid->np_int[idim] + 2*ngh;

    // local start and end index of local array
    grid->lbeg[idim]    = ngh;
    grid->lend[idim]    = ngh + grid->np_int[idim] - 1;

    // global start and end index of global array
    grid->gbeg[idim] = ngh;
    grid->gend[idim] = grid->gbeg[idim] + grid->np_int_glob[idim] - 1;

    // local start and end index of global array
    grid->beg[idim] = grd->beg[idim] - grd->gbeg[idim] + grid->gbeg[idim];
    grid->end[idim] = grid->beg[idim] + grid->np_tot[idim] - 1;

    // ===================== Global Grid =================================
    // First copy the global interior left/right interface values
    grid->xl_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->xr_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->x_glob[idim]  = ARRAY_1D(grid->np_tot_glob[idim], double);
    grid->dx_glob[idim] = ARRAY_1D(grid->np_tot_glob[idim], double);

    xl = grid->xl_glob[idim];
    xr = grid->xr_glob[idim];
    dx = grid->dx_glob[idim];
    x  = grid->x_glob[idim];

    ibeg = grid->gbeg[idim];
    iend = grid->gend[idim];

    for (i=ibeg; i<= iend; i++){
      xl[i] = grd->xl_glob[idim][i - ibeg + grd->gbeg[idim]];
      xr[i] = grd->xr_glob[idim][i - ibeg + grd->gbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // Now the boundary values
    #if GEOMETRY == CARTESIAN
      for (i=0; i<ngh; i++){
        dx[i] = dx[ibeg];
        xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
        xr[i] = xl[i] + dx[ibeg];

        dx[iend+i+1] = dx[iend];
        xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
        xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
      }
    #elif GEOMETRY == SPHERICAL
      // boundary points of the global array
      if (grid->type[idim] == LOGARITHMIC_INC_GRID ||
          grid->type[idim] == LOGARITHMIC_DEC_GRID){

        for (i=0; i<ngh; i++){
          xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
          xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
          dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];

          xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
          xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
          dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
        }

      }else if (grid->type[idim] == UNIFORM_GRID){ // use the dx from ibeg and extend to ghost cell.
        for (i=0; i<ngh; i++){
          dx[i] = dx[ibeg];
          xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
          xr[i] = xl[i] + dx[ibeg];

          dx[iend+i+1] = dx[iend];
          xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
          xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
        }
      }else if (grid->type[idim] == LOGARITHMIC_SYM_GRID){
        alpha = RuntimeGet()->alpha_grid;
        xL = g_domBeg[idim];
        xR = g_domEnd[idim];

        t0b = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
        t1b = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

        t0e = ComputeLogSym_t(xl[iend], xL, xR, alpha);
        t1e = ComputeLogSym_t(xr[iend], xL, xR, alpha);

        dt = fabs(t1b-t0b);

        tlb = t0b;
        trb = t1b;

        tle = t0e;
        tre = t1e;

        for (i=0; i<ngh; i++){
          tlb -= dt;
          trb -= dt;
          xl[ibeg-i-1] = ComputeLogSym_y(tlb, xL, xR, alpha);
          xr[ibeg-i-1] = ComputeLogSym_y(trb, xL, xR, alpha);
          dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];

          tle += dt;
          tre += dt;
          xl[iend+i+1] = ComputeLogSym_y(tle, xL, xR, alpha);
          xr[iend+i+1] = ComputeLogSym_y(tre, xL, xR, alpha);
          dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
        }
      }
    #endif

    // Now calculate the cell centers
    #if GEOMETRY == CARTESIAN
      for (i=0; i<grid->np_tot_glob[idim]; i++){
        x[i] = 0.5*(xl[i] + xr[i]);
      }
    #elif GEOMETRY == SPHERICAL
      for (i=ibeg-ngh; i<=iend+ngh; i++){
        xLL = grid->xl_glob[idim][i];
        xRR = grid->xr_glob[idim][i];

        if (idim == IDIR){
          grid->x_glob[idim][i] = (3./4.)*(POW4(xRR) - POW4(xLL))/(POW3(xRR) - POW3(xLL));
        }else if (idim == JDIR){
          grid->x_glob[idim][i] = (sin(xRR) - sin(xLL) + xLL*cos(xLL) - xRR*cos(xRR))/(cos(xLL) - cos(xRR));
        }else{
          grid->x_glob[idim][i] = 0.5*(xLL + xRR);
        }
      }
    #endif

    // ===================== Local Grid =================================

    grid->x[idim]      = ARRAY_1D(grid->np_tot[idim], double);
    grid->xl[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->xr[idim]     = ARRAY_1D(grid->np_tot[idim], double);
    grid->dx[idim]     = ARRAY_1D(grid->np_tot[idim], double);

    xl = grid->xl[idim];
    xr = grid->xr[idim];
    dx = grid->dx[idim];

    ibeg = grid->lbeg[idim];
    iend = grid->lend[idim];

    // copy the left and right coordinates from the original Pluto grid
    // The rest will be calculated
    for (i=ibeg; i<=iend; i++){
      xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
      xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // Now boundary ponits if only it is a physical boundary,
    // For non-physical boundary, we perform boundary value exchange between procs


    if (grid->lbound[idim] != 0){
      #if GEOMETRY == CARTESIAN
        for (i=0; i<ngh; i++){
          dx[i] = dx[ibeg];
          xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
          xr[i] = xl[i] + dx[ibeg];
        }
      #elif GEOMETRY == SPHERICAL
        // populate the ghost coordinate as per logarithmic rule
        if (grid->type[idim] == LOGARITHMIC_INC_GRID ||
            grid->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
            xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }

        }else if (grid->type[idim] == UNIFORM_GRID){
          // use the dx from ibeg and extend to ghost cell.
          for (i=0; i<ngh; i++){
            dx[i] = dx[ibeg];
            xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
            xr[i] = xl[i] + dx[ibeg];
          }

        }else if (grid->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[idim];
          xR = g_domEnd[idim];

          t0 = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;
          for (i=0; i<ngh; i++){
            tl -= dt;
            tr -= dt;

            xl[ibeg-i-1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[ibeg-i-1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }
        }
      #endif
    }

    if (grid->rbound[idim] != 0){
      #if GEOMETRY == CARTESIAN
        for (i=0; i<ngh; i++){
          dx[iend+i+1] = dx[iend];
          xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
          xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
        }
      #elif GEOMETRY == SPHERICAL
        // populate the ghost coordinate as per logarithmic rule
        if (grid->type[idim] == LOGARITHMIC_INC_GRID ||
            grid->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
            xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }

        }else if (grid->type[idim] == UNIFORM_GRID){ // use the dx from iend and extend to ghost cell.
          for (i=0; i<ngh; i++){
            dx[iend+i+1] = dx[iend];
            xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
            xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
          }

        }else if (grid->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[idim];
          xR = g_domEnd[idim];

          t0 = ComputeLogSym_t(xl[iend], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[iend], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;
          for (i=0; i<ngh; i++){
            tl += dt;
            tr += dt;

            xl[iend+i+1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[iend+i+1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }
        }
      #endif
    }
  }

  #ifdef PARALLEL
  CoordinateExchange(grid, grid->xl);
  CoordinateExchange(grid, grid->xr);
  CoordinateExchange(grid, grid->dx);
  #endif

  dlmin_loc = 1e99;
  for (idim=0; idim<3; idim++){
    // Now calculate the cell centers
    ibeg = grid->lbeg[idim];
    iend = grid->lend[idim];
    ngh  = grid->ngh[idim];

    x   = grid->x[idim];
    xl  = grid->xl[idim];
    xr  = grid->xr[idim];

    #if GEOMETRY == CARTESIAN
      for (i=0; i<grid->np_tot[idim]; i++){
        x[i] = 0.5*(xl[i] + xr[i]);
      }
    #elif GEOMETRY == SPHERICAL
      for (i=0; i<grid->np_tot[idim]; i++){
        if (idim == IDIR){
          x[i] = (3./4.)*(POW4(xr[i]) - POW4(xl[i]))/(POW3(xr[i]) - POW3(xl[i]));
        }else if (idim == JDIR){
          xLL = xl[i];
          xRR = xr[i];

          x[i] = (sin(xRR) - sin(xLL) + xLL*cos(xLL) - xRR*cos(xRR))/(cos(xLL) - cos(xRR));
        }else{
          x[i] = 0.5*(xl[i] + xr[i]);
        }
      }
    #endif

    dxmin_loc = 1e99;
    /* if not uniform then calculate the forward and backward difference */
    if (!grid->uniform || GEOMETRY != CARTESIAN){
      grid->dxp[idim] = ARRAY_1D(grid->np_tot[idim], double);
      grid->dxm[idim] = ARRAY_1D(grid->np_tot[idim], double);

      for (i=ibeg; i<= iend; i++){
        grid->dxp[idim][i] = x[i+1] - x[i];
        grid->dxm[idim][i] = x[i] - x[i-1];
        dxmin_loc = MIN(dxmin_loc,
                        MIN(grid->dxp[idim][i],
                            grid->dxm[idim][i]));
      }

      dxmin_glob = dxmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grid->dxmin[idim] = dxmin_glob;
      dlmin_loc = MIN(dlmin_loc, dxmin_glob);
    }
    dlmin_glob = dlmin_loc;
    #ifdef PARALLEL
    MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    #endif
    grid->dlmin = dlmin_glob;
  }

  grid->dV = ARRAY_3D(grid->np_tot[KDIR],
                      grid->np_tot[JDIR],
                      grid->np_tot[IDIR], double);

  double x1L, x1R, x2L, x2R, x3L, x3R;
  double *dx1 = grid->dx[IDIR];
  double *dx2 = grid->dx[JDIR];
  double *x1  = grid->x[IDIR];

  for (k=0; k<grid->np_tot[KDIR]; k++){
    for (j=0; j<grid->np_tot[JDIR]; j++){
      for (i=0; i<grid->np_tot[IDIR]; i++){
        x1L = grid->xl[IDIR][i];
        x1R = grid->xr[IDIR][i];

        x2L = grid->xl[JDIR][j];
        x2R = grid->xr[JDIR][j];


        #if GEOMETRY == CARTESIAN
        grid->dV[k][j][i] = grid->dx[IDIR][i]*
                            grid->dx[JDIR][j]*
                            grid->dx[KDIR][k];
        #elif GEOMETRY == SPHERICAL
        #if DIMENSIONS == 2
        grid->dV[k][j][i] = (1./3.)*(POW3(x1R) - POW3(x1L))*
                            fabs(cos(x2L) - cos(x2R))*
                            2.0*CONST_PI;
        #elif DIMENSIONS == 3
        grid->dV[k][j][i] = (1./3.)*(POW3(x1R) - POW3(x1L))*
                            fabs(cos(x2L) - cos(x2R))*
                            fabs(grid->dx[KDIR][k]);
        #endif
        #endif
      }
    }
  }

  double max_aspect = 0.;
  double min_aspect = 1e30;
    
  #if GEOMETRY == SPHERICAL
  ibeg = grid->lbeg[IDIR]; iend = grid->lend[IDIR];
  jbeg = grid->lbeg[JDIR]; jend = grid->lend[JDIR];
  
  for (j=jbeg; j<=jend; j++){
    for (i=ibeg; i<=iend; i++){
      max_aspect = MAX(max_aspect, x1[i]*dx2[j]/dx1[i]);
      min_aspect = MIN(min_aspect, x1[i]*dx2[j]/dx1[i]);      
    }
  }

  #ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &min_aspect, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &max_aspect, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif
  grid->min_aspect = min_aspect;
  grid->max_aspect = max_aspect;
  #endif

  // Now geometric factor for spherical grid
  #if GEOMETRY == SPHERICAL
  // geometric factos
  grid->Ri     = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->Sj     = ARRAY_1D(grid->np_tot[JDIR], double);
  grid->rp_fac = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->rm_fac = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->tp_fac = ARRAY_1D(grid->np_tot[JDIR], double);
  grid->tm_fac = ARRAY_1D(grid->np_tot[JDIR], double);

  xl = grid->xl[IDIR];
  xr = grid->xr[IDIR];
  x  = grid->x[IDIR];

  double r_coff, t_coff;

  for (i=grid->lbeg[IDIR]; i<=grid->lend[IDIR]; i++){
    r_coff          = 3./(POW3(xr[i]) - POW3(xl[i]));
    grid->Ri[i]     = (3./2.)*(POW2(xr[i]) - POW2(xl[i]))/((POW3(xr[i]) - POW3(xl[i]))*x[i]);
    grid->rp_fac[i] = r_coff*POW2(xr[i])/grid->dxp[IDIR][i];
    grid->rm_fac[i] = r_coff*POW2(xl[i])/grid->dxm[IDIR][i];
  }

  xl = grid->xl[JDIR];
  xr = grid->xr[JDIR];
  x  = grid->x[JDIR];

  for (j=grid->lbeg[JDIR]; j<=grid->lend[JDIR]; j++){
    t_coff          = 1./(cos(xl[j]) - cos(xr[j]));
    grid->Sj[j]     = grid->dx[JDIR][j]/(sin(x[j])*(cos(xl[j]) - cos(xr[j])));
    grid->tp_fac[j] = t_coff*sin(xr[j])/grid->dxp[JDIR][j];
    grid->tm_fac[j] = t_coff*sin(xl[j])/grid->dxm[JDIR][j];
  }
  #endif

  #if GEOMETRY != CARTESIAN
  grid->in  = fftw_malloc(grid->np_int[KDIR]*sizeof(dblcmplx));
  grid->out = fftw_malloc(grid->np_int[KDIR]*sizeof(dblcmplx));

  grid->fft_plan = fftw_plan_dft_1d(grid->np_int[KDIR],
                                    grid->in, grid->out,
                                    FFTW_FORWARD, FFTW_MEASURE);
  grid->ifft_plan = fftw_plan_dft_1d(grid->np_int[KDIR],
                                     grid->in, grid->out,
                                     FFTW_BACKWARD, FFTW_MEASURE);
  #endif

  #ifdef PARALLEL
  MPI_Comm_split(grid->comm, grid->coord[JDIR],
                 grid->coord[IDIR], &(grid->row_comm));

  MPI_Comm_split(grid->comm, grid->coord[IDIR],
                 grid->coord[JDIR], &(grid->col_comm));

  MPI_Comm_rank(grid->row_comm, &(grid->row_rank));
  MPI_Comm_rank(grid->col_comm, &(grid->col_rank));

  MPI_Comm_size(grid->row_comm, &(grid->row_nproc));
  MPI_Comm_size(grid->col_comm, &(grid->col_nproc));

  grid->lneib_row = (grid->row_rank - 1 < 0 || 
                     grid->row_rank - 1 > grid->row_nproc-1) 
                     ? MPI_PROC_NULL 
                     : grid->row_rank - 1;

  grid->rneib_row = (grid->row_rank + 1 < 0 || 
                     grid->row_rank + 1 > grid->row_nproc-1) 
                     ? MPI_PROC_NULL 
                     : grid->row_rank + 1;

  grid->lneib_col = (grid->col_rank - 1 < 0 || 
                     grid->col_rank - 1 > grid->col_nproc-1) 
                     ? MPI_PROC_NULL 
                     : grid->col_rank - 1;

  grid->rneib_col = (grid->col_rank + 1 < 0 || 
                     grid->col_rank + 1 > grid->col_nproc-1) 
                     ? MPI_PROC_NULL 
                     : grid->col_rank + 1;

  #if (GRAV_BOUNDARY == GRAV_PERIODIC)
    int left_rank, right_rank;
    int left_coord[3], right_coord[3];

    for (idim=0; idim<3; idim++){
      if (grid->lbound[idim] != 0){
        for (j=0; j<3; j++){
          left_coord[j] = grid->coord[j];
        }
        left_coord[idim] = grid->nproc[idim]-1;

        MPI_Cart_rank(grid->cartcomm,left_coord,&left_rank);
        grid->l_nbr[idim] = left_rank;
      }

      if (grid->rbound[idim] != 0){
        for (j=0; j<3; j++){
          right_coord[j] = grid->coord[j];
        }
        right_coord[idim] = 0;

        MPI_Cart_rank(grid->cartcomm,right_coord,&right_rank);
        grid->r_nbr[idim] = right_rank;
      }
    }
  #endif

  // Initialize structure for boundary exchange

  InitXchg(grid, &(grid->int_estruct2d),    MPI_INT, 2);
  InitXchg(grid, &(grid->int_estruct3d),    MPI_INT, 3);
  InitXchg(grid, &(grid->double_estruct2d), MPI_DOUBLE, 2);
  InitXchg(grid, &(grid->double_estruct3d), MPI_DOUBLE, 3);
  
  #if GEOMETRY == SPHERICAL
    InitXchg(grid, &(grid->complex_estruct2d), MPI_FFTW_COMPLEX, 2);
    InitXchg(grid, &(grid->complex_estruct3d), MPI_FFTW_COMPLEX, 3);
  #endif
  #endif
}

#if GEOMETRY == POLAR

/* *************************************************************** */
void MakeMGGridsPolar(MGGrid **grids, int mg_nlevel, Grid *grd)
/*!
 ***************************************************************** */
{
  int i, j, k, l, idim, iidim;
  int rank;
  int gp, ngh;
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  double *xl, *xr, *dx, *x, *dxp, *dxm;
  int ibeg, iend, ibeg_glob, iend_glob;
  int jbeg, jend;
  double alpha, xL, xR, t0, t1, tl, tr, dt, tle, tre, tlb, trb, t0e, t1e, t0b, t1b;
  int periods[3] = {0,0,0};
  int l_nbr_old[3], r_nbr_old[3];
#ifdef PARALLEL
  MPI_Comm old_comm;
#endif

  gp = MAX(grd->nghost[0],MAX(grd->nghost[1],grd->nghost[2]));

  int uniform = 1;

  for (l=0; l<mg_nlevel; l++){
    grids[l]->level = l;
    for (idim=0; idim<3; idim++){
      iidim = (idim == IDIR) ? idim : 3 - idim;

      grids[l]->lbound[iidim] = grd->lbound[idim];
      grids[l]->rbound[iidim] = grd->rbound[idim];
      grids[l]->nproc[iidim]  = grd->nproc[idim];
      grids[l]->coord[iidim]  = grd->rank_coord[idim];
      grids[l]->ngh[iidim]    = grd->nghost[idim];
      grids[l]->type[iidim]   = RuntimeGet()->patch_type[idim][1];

      periods[iidim] =  (RuntimeGet()->left_bound[idim] == PERIODIC ? 1:0)
                     || (RuntimeGet()->left_bound[idim] == SHEARING ? 1:0);

      grids[l]->xl_glob[iidim] = NULL;
      grids[l]->xr_glob[iidim] = NULL;
      grids[l]->dx_glob[iidim] = NULL;
      grids[l]->x_glob[iidim] = NULL;

      if (grd->uniform[idim] == 1){
        uniform *= 1;
      }else{
        uniform *= 0;
      }
    }
    grids[l]->uniform = uniform;
    grids[l]->gp = gp;

    #ifdef PARALLEL
      grids[l]->rank = prank;
      AL_Get_comm(SZ, &old_comm);
      AL_Get_nleft(SZ, l_nbr_old);
      AL_Get_nright(SZ, r_nbr_old);
      CreateSwappedCommunicator(grids[l]->nproc, periods,
                                old_comm, &grids[l]->comm);
      grids[l]->l_nbr = ARRAY_1D(3, int);
      grids[l]->r_nbr = ARRAY_1D(3, int);

      DIM_LOOP(idim){
        iidim = (idim == IDIR) ? idim : 3-idim;
        grids[l]->l_nbr[iidim] = l_nbr_old[idim];
        grids[l]->r_nbr[iidim] = r_nbr_old[idim];
      }
    #endif

    dlmin_loc = 1.e99;
    if (l==0){
      for (idim=0; idim<3; idim++){
        iidim = (idim == IDIR) ? 0 : 3 - idim;

        ngh = grids[l]->ngh[iidim];

        grids[l]->np_int_glob[iidim] = grd->np_int_glob[idim];
        grids[l]->np_tot_glob[iidim] = grids[l]->np_int_glob[iidim] + 2*ngh;

        grids[l]->np_int[iidim]  = grd->np_int[idim];
        grids[l]->np_tot[iidim]  = grids[l]->np_int[iidim] + 2*ngh;

        ibeg = grids[l]->lbeg[iidim]    = ngh;
        iend = grids[l]->lend[iidim]    = ngh + grids[l]->np_int[iidim] - 1;

        grids[l]->x[iidim]  = ARRAY_1D(grids[l]->np_tot[iidim], double);
        grids[l]->xl[iidim] = ARRAY_1D(grids[l]->np_tot[iidim], double);
        grids[l]->xr[iidim] = ARRAY_1D(grids[l]->np_tot[iidim], double);
        grids[l]->dx[iidim] = ARRAY_1D(grids[l]->np_tot[iidim], double);

        xl = grids[l]->xl[iidim];
        xr = grids[l]->xr[iidim];
        x  = grids[l]->x[iidim];
        dx = grids[l]->dx[iidim];

        // copy only the inter points, the boundary points will be calculated
        for (i=ibeg; i<=iend; i++){
          xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
          xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
          dx[i] = xr[i] - xl[i];
        }
      }
    }else{
      for (idim=0; idim<3; idim ++){
        ngh = grids[l]->ngh[idim];

        if (idim != KDIR){
          grids[l]->np_int_glob[idim] = (grids[l-1]->np_int_glob[idim])/2;
        }else{
          grids[l]->np_int_glob[idim] = grids[l-1]->np_int_glob[idim];
        }

        grids[l]->np_tot_glob[idim] = grids[l]->np_int_glob[idim] + 2*ngh;

        if (idim != KDIR){
          grids[l]->np_int[idim] = (grids[l-1]->np_int[idim])/2;
        }else{
          grids[l]->np_int[idim] = grids[l-1]->np_int[idim];
        }

        grids[l]->np_tot[idim] = grids[l]->np_int[idim] + 2*ngh;

        ibeg = grids[l]->lbeg[idim]    = ngh;
        iend = grids[l]->lend[idim]    = ngh + grids[l]->np_int[idim] - 1;

        grids[l]->x[idim]   = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xl[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->xr[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);
        grids[l]->dx[idim]  = ARRAY_1D(grids[l]->np_tot[idim], double);

        int fi = grids[l-1]->lbeg[idim];
        for (i=grids[l]->lbeg[idim]; i<= grids[l]->lend[idim]; i++){
          grids[l]->xl[idim][i] = grids[l-1]->xl[idim][fi];
          grids[l]->xr[idim][i] = grids[l-1]->xr[idim][fi+1];
          grids[l]->dx[idim][i] = grids[l]->xr[idim][i] - grids[l]->xl[idim][i];
          fi +=2 ;
        }
      }
    }

    // now boundary points
    for (idim=0; idim<3; idim++){
      iidim = (idim == IDIR) ? 0 : 3 - idim;

      ngh = grids[l]->ngh[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];
      dx  = grids[l]->dx[idim];

      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];

      if (grids[l]->lbound[idim] != 0){
        if (grids[l]->type[idim] == LOGARITHMIC_INC_GRID ||
            grids[l]->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
            xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }

        }else if(grids[l]->type[idim] == UNIFORM_GRID){
          for (i=0; i<ngh; i++){
            dx[i] = dx[ibeg];
            xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
            xr[i] = xl[i] + dx[ibeg];
          }

        }else if (grids[l]->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[iidim];
          xR = g_domEnd[iidim];

          t0 = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;
          for (i=0; i<ngh; i++){
            tl -= dt;
            tr -= dt;
            xl[ibeg-i-1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[ibeg-i-1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
          }
        }
      }

      if (grids[l]->rbound[idim] != 0){
        if (grids[l]->type[idim] == LOGARITHMIC_INC_GRID ||
            grids[l]->type[idim] == LOGARITHMIC_DEC_GRID){

          for (i=0; i<ngh; i++){
            xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
            xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }

        }else if (grids[l]->type[idim] == UNIFORM_GRID){
          for (i=0; i<ngh; i++){
            dx[iend+i+1] = dx[iend];
            xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
            xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
          }

        }else if (grids[l]->type[idim] == LOGARITHMIC_SYM_GRID){
          alpha = RuntimeGet()->alpha_grid;
          xL = g_domBeg[iidim];
          xR = g_domEnd[iidim];

          t0 = ComputeLogSym_t(xl[iend], xL, xR, alpha);
          t1 = ComputeLogSym_t(xr[iend], xL, xR, alpha);

          dt = fabs(t1-t0);

          tl = t0;
          tr = t1;

          for (i=0; i<ngh; i++){
            tl += dt;
            tr += dt;

            xl[iend+i+1] = ComputeLogSym_y(tl, xL, xR, alpha);
            xr[iend+i+1] = ComputeLogSym_y(tr, xL, xR, alpha);
            dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
          }

        }
      }
    }

    #ifdef PARALLEL
    CoordinateExchange(grids[l], grids[l]->xl);
    CoordinateExchange(grids[l], grids[l]->xr);
    CoordinateExchange(grids[l], grids[l]->dx);
    #endif

    dlmin_loc = 1e99;
    for (idim=0; idim<3; idim++){
      // Now calculate the cell centers
      ibeg = grids[l]->lbeg[idim];
      iend = grids[l]->lend[idim];
      ngh  = grids[l]->ngh[idim];

      x   = grids[l]->x[idim];
      xl  = grids[l]->xl[idim];
      xr  = grids[l]->xr[idim];

      if (idim == IDIR){
        for (i = ibeg-ngh; i <= iend+ngh; i++){
          x[i] = (2./3.)*(POW3(xr[i]) - POW3(xl[i]))/(POW2(xr[i]) - POW2(xl[i]));
        }
      }else{
        for (i = ibeg-ngh; i <= iend+ngh; i++){
          x[i] = 0.5*(xl[i] + xr[i]);
        }
      }

      dxmin_loc = 1e99;
      /*calculate the forward and backward difference */
      grids[l]->dxp[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);
      grids[l]->dxm[idim] = ARRAY_1D(grids[l]->np_tot[idim], double);

      for (i=ibeg; i<= iend; i++){
        grids[l]->dxp[idim][i] = x[i+1] - x[i];
        grids[l]->dxm[idim][i] = x[i] - x[i-1];
        dxmin_loc = MIN(dxmin_loc,
                        MIN(grids[l]->dxp[idim][i],
                            grids[l]->dxm[idim][i]));
      }

      dxmin_glob = dxmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grids[l]->dxmin[idim] = dxmin_glob;
      dlmin_loc = MIN(dlmin_loc, dxmin_glob);

      dlmin_glob = dlmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grids[l]->dlmin = dlmin_glob;

    }

    // calculate volume
    grids[l]->dV = ARRAY_3D(grids[l]->np_tot[KDIR],
                            grids[l]->np_tot[JDIR],
                            grids[l]->np_tot[IDIR], double);

    double x1L, x2L, x1R, x2R;

    for (k=0; k<grids[l]->np_tot[KDIR]; k++){
      for (j=0; j<grids[l]->np_tot[JDIR]; j++){
        for (i=0; i<grids[l]->np_tot[IDIR]; i++){

          x1L = grids[l]->xl[IDIR][i];
          x1R = grids[l]->xr[IDIR][i];

          grids[l]->dV[k][j][i] = 0.5*(POW2(x1R) - POW2(x1L))
                                     *grids[l]->dx[JDIR][j]
                                     *grids[l]->dx[KDIR][k];
        }
      }
    }
    
    double min_aspect = 1e99;
    double max_aspect = 0;
    
    double *dr = grids[l]->dx[IDIR];
    double *dz = grids[l]->dx[JDIR];
    
    ibeg = grids[l]->lbeg[IDIR]; iend = grids[l]->lend[IDIR];
    jbeg = grids[l]->lbeg[JDIR]; jend = grids[l]->lend[JDIR];
    
    for (j=jbeg; j<=jend; j++){
      for (i=ibeg; i<=iend; i++){
        min_aspect = MIN(min_aspect, dz[j]/dr[i]);
        max_aspect = MAX(max_aspect, dz[j]/dr[i]);        
      }
    }
    
    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, &min_aspect, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &max_aspect, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    #endif
    grids[l]->min_aspect = min_aspect;
    grids[l]->max_aspect = max_aspect;


    // Now geometric factor for polar grid
    // initialize geometric coefficients
    grids[l]->Ri      = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->rp_fac  = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->rm_fac  = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->zp_fac = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    grids[l]->zm_fac = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    

    // radial coefficients
    xl = grids[l]->xl[IDIR];
    xr = grids[l]->xr[IDIR];
    x  = grids[l]->x[IDIR];
    dxp = grids[l]->dxp[IDIR];
    dxm = grids[l]->dxm[IDIR];

    double r_coff, z_coff;

    for (i=grids[l]->lbeg[IDIR]; i<=grids[l]->lend[IDIR]; i++){
      r_coff              = 2./(POW2(xr[i]) - POW2(xl[i]));
      grids[l]->Ri[i]     = 2./(x[i]*(xr[i] + xl[i]));
      grids[l]->rp_fac[i] = r_coff*xr[i]/dxp[i];
      grids[l]->rm_fac[i] = r_coff*xl[i]/dxm[i];
    }

    // z coeeficients
    for (j=grids[l]->lbeg[JDIR]; j<=grids[l]->lend[JDIR]; j++){
      z_coff              = 1./grids[l]->dx[JDIR][j];
      grids[l]->zp_fac[j] = z_coff/grids[l]->dxp[JDIR][j];
      grids[l]->zm_fac[j] = z_coff/grids[l]->dxm[JDIR][j];
    }

    #ifdef PARALLEL
    // Split the cartesian communicator to row and column
    // coummunicator. (Used for tridiagonal solver)
    MPI_Comm_split(grids[l]->comm, grids[l]->coord[JDIR],
                   grids[l]->coord[IDIR], &(grids[l]->row_comm));

    MPI_Comm_split(grids[l]->comm, grids[l]->coord[IDIR],
                   grids[l]->coord[JDIR], &(grids[l]->col_comm));

    MPI_Comm_rank(grids[l]->row_comm, &(grids[l]->row_rank));
    MPI_Comm_rank(grids[l]->col_comm, &(grids[l]->col_rank));

    MPI_Comm_size(grids[l]->row_comm, &(grids[l]->row_nproc));
    MPI_Comm_size(grids[l]->col_comm, &(grids[l]->col_nproc));

    grids[l]->lneib_row = (grids[l]->row_rank - 1 < 0 || 
                           grids[l]->row_rank - 1 > grids[l]->row_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->row_rank - 1;

    grids[l]->rneib_row = (grids[l]->row_rank + 1 < 0 || 
                           grids[l]->row_rank + 1 > grids[l]->row_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->row_rank + 1;

    grids[l]->lneib_col = (grids[l]->col_rank - 1 < 0 || 
                           grids[l]->col_rank - 1 > grids[l]->col_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->col_rank - 1;

    grids[l]->rneib_col = (grids[l]->col_rank + 1 < 0 || 
                           grids[l]->col_rank + 1 > grids[l]->col_nproc-1) 
                           ? MPI_PROC_NULL 
                           : grids[l]->col_rank + 1;
    
    InitXchg(grids[l], &(grids[l]->int_estruct2d),     MPI_INT,          2);
    InitXchg(grids[l], &(grids[l]->int_estruct3d),     MPI_INT,          3);
    InitXchg(grids[l], &(grids[l]->double_estruct2d),  MPI_DOUBLE,       2);
    InitXchg(grids[l], &(grids[l]->double_estruct3d),  MPI_DOUBLE,       3);
    InitXchg(grids[l], &(grids[l]->complex_estruct2d), MPI_FFTW_COMPLEX, 2);
    InitXchg(grids[l], &(grids[l]->complex_estruct3d), MPI_FFTW_COMPLEX, 3);
    #endif


    for (idim=0; idim<3; idim++){
      grids[l]->dxbeg_root[idim] = grids[0]->dx[idim][grids[0]->lbeg[idim]-1];
      grids[l]->dxend_root[idim] = grids[0]->dx[idim][grids[0]->lend[idim]+1];
      grids[l]->xcbeg_root[idim] = grids[0]->x[idim][grids[0]->lbeg[idim]-1];
      grids[l]->xcend_root[idim] = grids[0]->x[idim][grids[0]->lend[idim]+1];
    }

    grids[l]->active = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, int);
    grids[l]->active_modes = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, int);

    grids[l]->a1 = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->c1 = ARRAY_1D(grids[l]->np_tot[IDIR], double);
    grids[l]->b1 = ARRAY_3D(grids[l]->np_int_glob[KDIR]/2 + 1,
                            grids[l]->np_tot[JDIR],
                            grids[l]->np_tot[IDIR], double);

    grids[l]->a2 = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    grids[l]->c2 = ARRAY_1D(grids[l]->np_tot[JDIR], double);
    grids[l]->b2 = ARRAY_3D(grids[l]->np_int_glob[KDIR]/2 + 1,
                            grids[l]->np_tot[IDIR],
                            grids[l]->np_tot[JDIR], double);

    grids[l]->omegaSOR_x1 = ARRAY_2D(grids[l]->np_int_glob[KDIR]/2 + 1,
                                     grids[l]->np_tot[JDIR], double);
    grids[l]->omegaSOR_x2 = ARRAY_2D(grids[l]->np_int_glob[KDIR]/2 + 1,
                                     grids[l]->np_tot[IDIR], double);

    CalculateMGOmegaSORPol(grids[l]);

    grids[l]->omegaSOR_glob = ARRAY_1D(grids[l]->np_int_glob[KDIR]/2 + 1, double);
    CalculateMGOmegaGlobalPol(grids[l]);
  }
}

/* *************************************************************** */
void MakeSingleGridPolar(MGGrid *grid, Grid *grd)
/*!
 ***************************************************************** */
{
  int i, j, k, idim, iidim;
  int rank;
  int gp = MAX(MAX(grd->nghost[0], grd->nghost[1]),grd->nghost[2]);
  double dxmin_loc, dxmin_glob, dlmin_loc, dlmin_glob;
  int ngh;
  double *xl, *xr, *x, *dx, *dxp, *dxm;
  int ibeg, iend, ibeg_glob, iend_glob;
  int jbeg, jend;
  double alpha, xL, xR, t0, t1, tl, tr, dt;
  double tle, tre, tlb, trb, t0e, t1e, t0b, t1b;
  int periods[3] = {0,0,0};
  int l_nbr_old[3], r_nbr_old[3];
#ifdef PARALLEL
  MPI_Comm old_comm;
#endif

  grid->gp = gp;

  dlmin_loc = 1e99;
  int uniform = 1;

  for (idim=0; idim<3; idim++){
    if (grd->uniform[idim] == 1){
      uniform *= 1;
    }else{
      uniform *= 0;
    }
  }
  grid->uniform = uniform;

  for (idim=0; idim<3; idim++){
    iidim = (idim == 0) ? idim : 3-idim;

    grid->lbound[iidim] = grd->lbound[idim];
    grid->rbound[iidim] = grd->rbound[idim];
    grid->nproc[iidim]  = grd->nproc[idim];
    grid->coord[iidim]  = grd->rank_coord[idim];

    grid->type[iidim] = RuntimeGet()->patch_type[idim][1];
    periods[iidim] =  (RuntimeGet()->left_bound[idim] == PERIODIC ? 1:0)
                   || (RuntimeGet()->left_bound[idim] == SHEARING ? 1:0);
  }

  #ifdef PARALLEL
  grid->rank = prank;
  AL_Get_comm(SZ, &old_comm);
  AL_Get_nleft(SZ, l_nbr_old);
  AL_Get_nright(SZ, r_nbr_old);

  CreateSwappedCommunicator(grid->nproc, periods,
                            old_comm, &grid->comm);
  grid->l_nbr = ARRAY_1D(3, int);
  grid->r_nbr = ARRAY_1D(3, int);
  DIM_LOOP(idim){
    iidim = (idim ==IDIR) ? idim : 3-idim;
    grid->l_nbr[iidim] = l_nbr_old[idim];
    grid->r_nbr[iidim] = r_nbr_old[idim];
  }
  #endif

  for (idim=0; idim<3; idim++){
    iidim = (idim == 0) ? idim : 3-idim;

    ngh = grid->ngh[iidim] = grd->nghost[idim];

    grid->np_int_glob[iidim] = grd->np_int_glob[idim];
    grid->np_tot_glob[iidim] = grid->np_int_glob[iidim] + 2*ngh;

    grid->np_int[iidim]    = grd->np_int[idim];
    grid->np_tot[iidim]    = grid->np_int[iidim] + 2*ngh;

    // local start and end index of local array
    grid->lbeg[iidim]    = ngh;
    grid->lend[iidim]    = ngh + grid->np_int[iidim] - 1;

    // global start and end index of global array
    grid->gbeg[iidim] = ngh;
    grid->gend[iidim] = grid->gbeg[iidim] + grid->np_int_glob[iidim] - 1;

    // local start and end index of global array
    grid->beg[iidim] = grd->beg[idim] - grd->gbeg[idim] + grid->gbeg[iidim];
    grid->end[iidim] = grid->beg[iidim] + grid->np_tot[iidim] - 1;

    // ===================== Global Grid =================================
    // First copy the global interior left/right interface values
    grid->xl_glob[iidim] = ARRAY_1D(grid->np_tot_glob[iidim], double);
    grid->xr_glob[iidim] = ARRAY_1D(grid->np_tot_glob[iidim], double);
    grid->x_glob[iidim]  = ARRAY_1D(grid->np_tot_glob[iidim], double);
    grid->dx_glob[iidim] = ARRAY_1D(grid->np_tot_glob[iidim], double);

    xl = grid->xl_glob[iidim];
    xr = grid->xr_glob[iidim];
    dx = grid->dx_glob[iidim];
    x  = grid->x_glob[iidim];

    ibeg = grid->gbeg[iidim];
    iend = grid->gend[iidim];

    for (i=ibeg; i<= iend; i++){
      xl[i] = grd->xl_glob[idim][i - ibeg + grd->gbeg[idim]];
      xr[i] = grd->xr_glob[idim][i - ibeg + grd->gbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // boundary points of the global array
    if (grid->type[iidim] == LOGARITHMIC_INC_GRID ||
        grid->type[iidim] == LOGARITHMIC_DEC_GRID){

      for (i=0; i<ngh; i++){
        xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
        xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
        dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];

        xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
        xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
        dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
      }

    }else if (grid->type[iidim] == UNIFORM_GRID){
      for (i=0; i<ngh; i++){
        // use the dx from ibeg and extend to ghost cell.
        dx[i] = dx[ibeg];
        xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
        xr[i] = xl[i] + dx[ibeg];

        dx[iend+i+1] = dx[iend];
        xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
        xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
      }

    }else if (grid->type[iidim] == LOGARITHMIC_SYM_GRID){
      alpha = RuntimeGet()->alpha_grid;
      xL = g_domBeg[idim];
      xR = g_domEnd[idim];

      t0b = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
      t1b = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

      t0e = ComputeLogSym_t(xl[iend], xL, xR, alpha);
      t1e = ComputeLogSym_t(xr[iend], xL, xR, alpha);

      dt = fabs(t1b-t0b);

      tlb = t0b;
      trb = t1b;

      tle = t0e;
      tre = t1e;

      for (i=0; i<ngh; i++){
        tlb -= dt;
        trb -= dt;

        xl[ibeg-i-1] = ComputeLogSym_y(tlb, xL, xR, alpha);
        xr[ibeg-i-1] = ComputeLogSym_y(trb, xL, xR, alpha);
        dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];

        tle += dt;
        tre += dt;
        xl[iend+i+1] = ComputeLogSym_y(tle, xL, xR, alpha);
        xr[iend+i+1] = ComputeLogSym_y(tre, xL, xR, alpha);
        dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
      }

    }

    // Now calculate the cell centers
    for (i=ibeg-ngh; i<=iend+ngh; i++){
      if (idim == IDIR){
        double xLL = grid->xl_glob[iidim][i];
        double xRR = grid->xr_glob[iidim][i];

        grid->x_glob[iidim][i] = (2./3.)*(POW3(xRR) - POW3(xLL))/(POW2(xRR) - POW2(xLL));
      }else{
        grid->x_glob[iidim][i] = 0.5*(grid->xl_glob[iidim][i] + grid->xr_glob[iidim][i]);
      }
    }

    // ===================== Local Grid =================================

    grid->x[iidim]      = ARRAY_1D(grid->np_tot[iidim], double);
    grid->xl[iidim]     = ARRAY_1D(grid->np_tot[iidim], double);
    grid->xr[iidim]     = ARRAY_1D(grid->np_tot[iidim], double);
    grid->dx[iidim]     = ARRAY_1D(grid->np_tot[iidim], double);

    xl = grid->xl[iidim];
    xr = grid->xr[iidim];
    dx = grid->dx[iidim];

    ibeg = grid->lbeg[iidim];
    iend = grid->lend[iidim];

    // copy the left and right coordinates from the original Pluto grid
    // The rest will be calculated
    for (i=ibeg; i<=iend; i++){
      xl[i] = grd->xl[idim][i - ibeg + grd->lbeg[idim]];
      xr[i] = grd->xr[idim][i - ibeg + grd->lbeg[idim]];
      dx[i] = xr[i] - xl[i];
    }

    // Now boundary ponits if only it is a physical boundary,
    // For non-physical boundary, we perform boundary value exchange between procs

    if (grid->lbound[iidim] != 0){

      if (grid->type[iidim] == LOGARITHMIC_INC_GRID ||
          grid->type[iidim] == LOGARITHMIC_DEC_GRID){
        // populate the ghost coordinate as per logarithmic rule

        for (i=0; i<ngh; i++){
          xl[ibeg-i-1] = POW2(xl[ibeg-i])/xl[ibeg-i+1];
          xr[ibeg-i-1] = POW2(xr[ibeg-i])/xr[ibeg-i+1];
          dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
        }

      }else if (grid->type[iidim] == UNIFORM_GRID){

        for (i=0; i<ngh; i++){
          // use the dx from ibeg and extend to ghost cell.
          dx[i] = dx[ibeg];
          xl[i] = xl[ibeg] - (double)(ngh - i)*dx[ibeg];
          xr[i] = xl[i] + dx[ibeg];
        }

      }else if (grid->type[iidim] == LOGARITHMIC_SYM_GRID){
        alpha = RuntimeGet()->alpha_grid;
        xL = g_domBeg[idim];
        xR = g_domEnd[idim];

        t0 = ComputeLogSym_t(xl[ibeg], xL, xR, alpha);
        t1 = ComputeLogSym_t(xr[ibeg], xL, xR, alpha);

        dt = fabs(t1-t0);

        tl = t0;
        tr = t1;
        for (i=0; i<ngh; i++){
          tl -= dt;
          tr -= dt;

          xl[ibeg-i-1] = ComputeLogSym_y(tl, xL, xR, alpha);
          xr[ibeg-i-1] = ComputeLogSym_y(tr, xL, xR, alpha);
          dx[ibeg-i-1] = xr[ibeg-i-1] - xl[ibeg-i-1];
        }
      }
    }

    if (grid->rbound[iidim] != 0){
      if (grid->type[iidim] == LOGARITHMIC_INC_GRID ||
          grid->type[iidim] == LOGARITHMIC_DEC_GRID){
        // populate the ghost coordinate as per logarithmic rule

        for (i=0; i<ngh; i++){
          xl[iend+i+1] = POW2(xl[iend+i])/xl[iend+i-1];
          xr[iend+i+1] = POW2(xr[iend+i])/xr[iend+i-1];
          dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
        }

      }else if (grid->type[iidim] == UNIFORM_GRID){
        for (i=0; i<ngh; i++){
          // use the dx from iend and extend to ghost cell.
          dx[iend+i+1] = dx[iend];
          xl[iend+i+1] = xl[iend] + (double)(i + 1)*dx[iend];
          xr[iend+i+1] = xl[iend] + (double)(i + 2)*dx[iend];
        }

      }else if (grid->type[iidim] == LOGARITHMIC_SYM_GRID){
        alpha = RuntimeGet()->alpha_grid;
        xL = g_domBeg[idim];
        xR = g_domEnd[idim];

        t0 = ComputeLogSym_t(xl[iend], xL, xR, alpha);
        t1 = ComputeLogSym_t(xr[iend], xL, xR, alpha);

        dt = fabs(t1-t0);

        tl = t0;
        tr = t1;
        for (i=0; i<ngh; i++){
          tl += dt;
          tr += dt;

          xl[iend+i+1] = ComputeLogSym_y(tl, xL, xR, alpha);
          xr[iend+i+1] = ComputeLogSym_y(tr, xL, xR, alpha);
          dx[iend+i+1] = xr[iend+i+1] - xl[iend+i+1];
        }
      }
    }
  }

  #ifdef PARALLEL
  CoordinateExchange(grid, grid->xl);
  CoordinateExchange(grid, grid->xr);
  CoordinateExchange(grid, grid->dx);
  #endif

  dlmin_loc = 1e99;
  for (idim=0; idim<3; idim++){
    // Now calculate the cell centers
    ibeg = grid->lbeg[idim];
    iend = grid->lend[idim];
    ngh  = grid->ngh[idim];

    x   = grid->x[idim];
    xl  = grid->xl[idim];
    xr  = grid->xr[idim];

    for (i=0; i<grid->np_tot[idim]; i++){
      if (idim == IDIR){
        x[i] = (2./3.)*(POW3(xr[i]) - POW3(xl[i]))/(POW2(xr[i]) - POW2(xl[i]));
      }else{
        x[i] = 0.5*(xl[i] + xr[i]);
      }
    }

    dxmin_loc = 1e99;
    /* if not uniform then calculate the forward and backward difference */
    grid->dxp[idim] = ARRAY_1D(grid->np_tot[idim], double);
    grid->dxm[idim] = ARRAY_1D(grid->np_tot[idim], double);

    for (i=ibeg; i<= iend; i++){
      grid->dxp[idim][i] = x[i+1] - x[i];
      grid->dxm[idim][i] = x[i] - x[i-1];
      dxmin_loc = MIN(dxmin_loc,
                      MIN(grid->dxp[idim][i],
                          grid->dxm[idim][i]));

      dxmin_glob = dxmin_loc;
      #ifdef PARALLEL
      MPI_Allreduce(&dxmin_loc, &dxmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
      #endif
      grid->dxmin[idim] = dxmin_glob;
      dlmin_loc = MIN(dlmin_loc, dxmin_glob);
    }
    dlmin_glob = dlmin_loc;
    #ifdef PARALLEL
    MPI_Allreduce(&dlmin_loc, &dlmin_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    #endif
    grid->dlmin = dlmin_glob;
  }

  grid->dV = ARRAY_3D(grid->np_tot[KDIR],
                      grid->np_tot[JDIR],
                      grid->np_tot[IDIR], double);

  double x1L, x1R;

  for (k=0; k<grid->np_tot[KDIR]; k++){
    for (j=0; j<grid->np_tot[JDIR]; j++){
      for (i=0; i<grid->np_tot[IDIR]; i++){
        x1L = grid->xl[IDIR][i];
        x1R = grid->xr[IDIR][i];

        grid->dV[k][j][i] = 0.5*(POW2(x1R) - POW2(x1L))
                               *grid->dx[JDIR][j]
                               *grid->dx[KDIR][k];
      }
    }
  }
  
  double min_aspect = 1.e99;
  double max_aspect = 0.;
  
  double *dr = grid->dx[IDIR];
  double *dz = grid->dx[JDIR];
  
  ibeg = grid->lbeg[IDIR]; iend = grid->lend[IDIR];
  jbeg = grid->lbeg[JDIR]; jend = grid->lend[JDIR];
  
  for (j=jbeg; j<=jend; j++){
    for (i=ibeg; i<=iend; i++){
      min_aspect = MIN(min_aspect, dz[j]/dr[i]);
      max_aspect = MAX(max_aspect, dz[j]/dr[i]);
    }
  }

  #ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &min_aspect, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &max_aspect, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  #endif

  grid->min_aspect = min_aspect;
  grid->max_aspect = max_aspect;

  // Now geometric factor for polar grid
  // geometric factos
  grid->Ri      = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->rp_fac  = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->rm_fac  = ARRAY_1D(grid->np_tot[IDIR], double);
  grid->zp_fac  = ARRAY_1D(grid->np_tot[JDIR], double);
  grid->zm_fac  = ARRAY_1D(grid->np_tot[JDIR], double);

  xl = grid->xl[IDIR];
  xr = grid->xr[IDIR];
  x  = grid->x[IDIR];

  double r_coff, z_coff;

  for (i=grid->lbeg[IDIR]; i<=grid->lend[IDIR]; i++){
    r_coff           = 2./(POW2(xr[i]) - POW2(xl[i]));
    grid->Ri[i]      = 2./((xr[i] + xl[i])*x[i]);
    grid->rp_fac[i]  = r_coff*xr[i]/grid->dxp[IDIR][i];
    grid->rm_fac[i]  = r_coff*xl[i]/grid->dxm[IDIR][i];
  }

  for (j=grid->lbeg[JDIR]; j<=grid->lend[JDIR]; j++){
    z_coff          = 1./grid->dx[JDIR][j];
    grid->zp_fac[j] = z_coff/grid->dxp[JDIR][j];
    grid->zm_fac[j] = z_coff/grid->dxm[JDIR][j];
  }


  grid->in  = fftw_malloc(grid->np_int[KDIR]*sizeof(dblcmplx));
  grid->out = fftw_malloc(grid->np_int[KDIR]*sizeof(dblcmplx));

  grid->fft_plan = fftw_plan_dft_1d(grid->np_int[KDIR],
                                    grid->in, grid->out,
                                    FFTW_FORWARD, FFTW_MEASURE);
  grid->ifft_plan = fftw_plan_dft_1d(grid->np_int[KDIR],
                                     grid->in, grid->out,
                                     FFTW_BACKWARD, FFTW_MEASURE);

  #ifdef PARALLEL
    MPI_Comm_split(grid->comm, grid->coord[JDIR],
                  grid->coord[IDIR], &(grid->row_comm));

    MPI_Comm_split(grid->comm, grid->coord[IDIR],
                  grid->coord[JDIR], &(grid->col_comm));

    MPI_Comm_rank(grid->row_comm, &(grid->row_rank));
    MPI_Comm_rank(grid->col_comm, &(grid->col_rank));

    MPI_Comm_size(grid->row_comm, &(grid->row_nproc));
    MPI_Comm_size(grid->col_comm, &(grid->col_nproc));

    grid->lneib_row = (grid->row_rank - 1 < 0 || 
                       grid->row_rank - 1 > grid->row_nproc-1) 
                       ? MPI_PROC_NULL 
                       : grid->row_rank - 1;

    grid->rneib_row = (grid->row_rank + 1 < 0 || 
                       grid->row_rank + 1 > grid->row_nproc-1) 
                       ? MPI_PROC_NULL 
                       : grid->row_rank + 1;

    grid->lneib_col = (grid->col_rank - 1 < 0 || 
                       grid->col_rank - 1 > grid->col_nproc-1) 
                       ? MPI_PROC_NULL 
                       : grid->col_rank - 1;

    grid->rneib_col = (grid->col_rank + 1 < 0 || 
                       grid->col_rank + 1 > grid->col_nproc-1) 
                       ? MPI_PROC_NULL 
                       : grid->col_rank + 1;

    InitXchg(grid, &(grid->int_estruct2d),     MPI_INT,          2);
    InitXchg(grid, &(grid->int_estruct3d),     MPI_INT,          3);
    InitXchg(grid, &(grid->double_estruct2d),  MPI_DOUBLE,       2);
    InitXchg(grid, &(grid->double_estruct3d),  MPI_DOUBLE,       3);
    InitXchg(grid, &(grid->complex_estruct2d), MPI_FFTW_COMPLEX, 2);
    InitXchg(grid, &(grid->complex_estruct3d), MPI_FFTW_COMPLEX, 3);
  #endif

  CheckPolarGrid(grid);
}

#endif

/* *************************************************************** */
void FreeMGGrid(MGGrid *grid)
/*!
 ***************************************************************** */
{
  int idim;
  for (idim=0; idim<3; idim++){
    FreeArray1D((void *) grid->x[idim]);
    FreeArray1D((void *) grid->xl[idim]);
    FreeArray1D((void *) grid->xr[idim]);
    FreeArray1D((void *) grid->dx[idim]);
    if (!grid->uniform || GEOMETRY != CARTESIAN){
      FreeArray1D((void *) grid->dxp[idim]);
      FreeArray1D((void *) grid->dxm[idim]);
    }
    if (grid->xl_glob[idim] != NULL) FreeArray1D((void *)grid->xl_glob[idim]);
    if (grid->xr_glob[idim] != NULL) FreeArray1D((void *)grid->xr_glob[idim]);
    if (grid->dx_glob[idim] != NULL) FreeArray1D((void *)grid->dx_glob[idim]);
    if (grid->x_glob[idim]  != NULL) FreeArray1D((void *)grid->x_glob[idim]);
  }
  #ifdef PARALLEL
    FreeArray1D((void *) grid->l_nbr);
    FreeArray1D((void *) grid->r_nbr);
  #endif

  FreeArray3D((void ***) grid->dV);
  #if GEOMETRY == SPHERICAL
  if (grid->rp_fac  != NULL) FreeArray1D((void *) grid->rp_fac);
  if (grid->rm_fac  != NULL) FreeArray1D((void *) grid->rm_fac);
  if (grid->tp_fac != NULL) FreeArray1D((void *) grid->tp_fac);
  if (grid->tm_fac != NULL) FreeArray1D((void *) grid->tm_fac);
  if (grid->Ri      != NULL) FreeArray1D((void *) grid->Ri);
  if (grid->Sj      != NULL) FreeArray1D((void *) grid->Sj);
  #elif GEOMETRY == POLAR
  if (grid->Ri      != NULL) FreeArray1D((void *) grid->Ri);
  if (grid->rp_fac  != NULL) FreeArray1D((void *) grid->rp_fac);
  if (grid->rm_fac  != NULL) FreeArray1D((void *) grid->rm_fac);
  if (grid->zp_fac != NULL) FreeArray1D((void *) grid->zp_fac);
  if (grid->zm_fac != NULL) FreeArray1D((void *) grid->zm_fac);
  #endif

  free(grid);
}

/* *************************************************************** */
double ComputeLogSym_t(double y, double xL, double xR, double alpha)
/*!
 ***************************************************************** */
{
  double x_mid = (xL+xR)/2;
  double xL_shifted = xL - x_mid;
  double xR_shifted = xR - x_mid;

  double max_abs = fmax(fabs(xL_shifted),fabs(xR_shifted));
  double y_shifted = y - x_mid;

  double abs_xL = fabs(xL);
  double ratio = fabs(y_shifted) / max_abs;
  double t;

#if GEOMETRY == CARTESIAN
  t = DSIGN(y_shifted)*(1.0 - (pow(1.0 + alpha, 1.0 - ratio) - 1.0) / alpha);
#else
  t = DSIGN(y_shifted)*log(1.+ratio*(exp(alpha)-1.0))/alpha;
#endif

  return t;
}

/* *************************************************************** */
double ComputeLogSym_y(double t, double xL, double xR, double alpha)
/*!
 ***************************************************************** */
{
  double x_mid = (xL+xR)/2;
  double xL_shifted = xL - x_mid;
  double xR_shifted = xR - x_mid;

  double max_abs = fmax(fabs(xL_shifted),fabs(xR_shifted));

  double abs_xL = fabs(xL);
  double abs_t = fabs(t);
  double y_shifted;

#if GEOMETRY == CARTESIAN
  y_shifted = max_abs * DSIGN(t)* (1.0 - log(1.0 + alpha * (1.0 - abs_t)) / log(1.0 + alpha));
#else
  y_shifted = max_abs * DSIGN(t) *(exp(alpha*fabs(t))-1.0)/(exp(alpha)-1.);
#endif

  return y_shifted + x_mid;
}

/* *************************************************************** */
void CheckPolarGrid(MGGrid *grid)
/*!
 ***************************************************************** */
{
  int nx1_glob = grid->np_int_glob[IDIR];

  if (grid->type[IDIR] == UNIFORM_GRID){
    if (g_domBeg[IDIR] - NPAD_JAMES*grid->dx[IDIR][IBEG] < 0.){
      if (prank ==0) {
        printf("The current grid configuration is not valid for uniform grid.\n"
               "With the current resolution and values of R_max, the R_min must be > %.4lf\n",
               g_domEnd[IDIR]/(double)(1 + (double)nx1_glob/(double)(NPAD_JAMES+1)));
      }
      QUIT_PLUTO(1);
    }
  }
}
