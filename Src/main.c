/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief PLUTO main function.

  The file main.c contains the PLUTO main function and several other
  top-level routines.
  main() provides basic code initialization, handles the the principal
  integration loop and calls the output driver write_data.c.
  Other useful functions contained in this file are Integrate() which does
  the actual integration, NextTimeStep() responsible for computing the
  next time step based on the information available at the last time
  level.

  The standard integration loop consists of the following steps:

   - Check for last step & adjust dt if necessary
   - Dump log information, n, t(n), dt(n), MAX_MACH(n-1), etc..
   - Check output/analysis:  t(n) < tout < t(n)+dt(n)
   - write to disk/call analysis using {U(n), t(n), dt(n)}
   - Advance solution using dt(n): U(n) --> U(n+1)
   - Increment t(n+1) = t(n) + dt(n)
   - [MPI] Show dominant time step (n)
   - Get next time step dt(n+1)
   - [MPI] reduction operations (n)
   - Increment n --> n+1

  \author A. Mignone (andrea.mignone@unito.it)
  \date   Oct 07, 2022
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "globals.h"

#ifndef SHOW_TIME_STEPS
  #define SHOW_TIME_STEPS  NO  /* Show time steps due to different processes */
#endif
#ifndef SHOW_TIMING
  #define SHOW_TIMING      NO  /* Compute CPU timing between steps */
#endif
#ifndef SHOW_TO_SCREEN
  #define SHOW_TO_SCREEN   YES /* Show simulation info on screen in parallel mode */
#endif
#ifndef OFF_GRAVITY_DT
  #define OFF_GRAVITY_DT   NO /* Whether to turnoff gravity timescale */
#endif
#if DUST_FLUID
  #ifndef DUST_SELF_GRAV
    #define DUST_SELF_GRAV  NO /* Whether to consider dust self-gravity */
  #endif
#endif

static double   NextTimeStep (timeStep *, Runtime *, Grid *);
static char *TotalExecutionTime (double);
static void CheckForOutput (Data *, Runtime *, time_t, Grid *);
static void CheckForAnalysis (Data *, Runtime *, Grid *);
static int  CheckForPotentialSolution(Runtime *, time_t, Grid *);

/* ********************************************************************* */
int main (int argc, char *argv[])
/*!
 * Start PLUTO, initialize functions, define data structures and
 * handle the main integration loop.
 *
 * \param [in] argc Argument counts.
 * \param [in] argv Array of pointers to the strings.
 * \return This function return 0 on normal exit.
 *
 *********************************************************************** */
{
  int    nv, idim, err;
  char   first_step=1, last_step = 0;
  char   input_file[128];
  double scrh;
  Data   data;
  clock_t clock_beg, clock_end; /* measures CPU time */
  time_t  tbeg, tend;           /* measures the real time */
  Grid      grd[3];
  timeStep Dts;
  cmdLine  cmd_line;
  Runtime  runtime;

/* --------------------------------------------------------
   0. Initialize environment
   -------------------------------------------------------- */

#ifdef PARALLEL
  AL_Init (&argc, &argv);
  MPI_Comm_rank (MPI_COMM_WORLD, &prank);
#endif

  time (&tbeg);

/* --------------------------------------------------------
   0a. Parse command line option & read input file
   -------------------------------------------------------- */

  ParseCmdLineArgs (argc, argv, input_file, &cmd_line);
  if (prank == 0) RuntimeSetup (&runtime, &cmd_line, input_file);
#ifdef PARALLEL
  MPI_Bcast (&runtime,  sizeof (Runtime) , MPI_BYTE, 0, MPI_COMM_WORLD);
#endif
  RuntimeSet (&runtime);

/* --------------------------------------------------------
   0b. Open log file for the first time
   -------------------------------------------------------- */

  if (cmd_line.restart == NO && cmd_line.h5restart == NO){
    LogFileOpen (runtime.log_dir, "w");
  }else{
    LogFileOpen (runtime.log_dir, "a");
  }
  ShowConfig  (argc, argv, input_file);

/* --------------------------------------------------------
   0c. Initialize parallel environment, grid, memory
       allocation.
   -------------------------------------------------------- */

  data.Dts = &Dts;
  Initialize (&data, &runtime, grd, &cmd_line);

/* --------------------------------------------------------
   0d. Initialize members of timeStep structure
   -------------------------------------------------------- */

  Dts.cmax      = ARRAY_1D(NMAX_POINT, double);
  Dts.invDt_hyp = 0.0;
  Dts.invDt_par = 0.5e-38;
  Dts.dt_cool   = 1.e38;
  Dts.cfl       = runtime.cfl;
  Dts.cfl_par   = runtime.cfl_par;
  Dts.rmax_par  = runtime.rmax_par;
  Dts.Nsts      = Dts.Nrkc = Dts.Nrkl = 0;
#if PARTICLES != NO
  #if PARTICLES == PARTICLES_CR
  Dts.Nsub_particles  = MAX(1, -PARTICLES_CR_NSUB);
  #else
  Dts.Nsub_particles = 1;
  #endif
  Dts.invDt_particles  = 1.e-38;
  Dts.omega_particles  = 1.e-38;
  Dts.particles_tstart = runtime.particles_tstart;
  
  #if PARTICLES == PARTICLES_SINK
    #if (ACTIVE_SINK == YES && NBODY_FORCE == YES)
      #if SINK_BOUNDARY == PERIODIC
      if (prank==0) printf("Calculating EwaldField...\n");
      CalculateEwaldField();
      if (prank==0) printf("Done.\n");
      #endif
    #endif
  #endif
#endif

  g_stepNumber = 0;

/* --------------------------------------------------------
   0e. Check if restart is necessary.
       If not, write initial condition to disk.
   ------------------------------------------------------- */

  if (cmd_line.restart == YES) {
    RestartFromFile (&data, &runtime, cmd_line.nrestart, DBL_OUTPUT, grd);
    #if PARTICLES
    if (cmd_line.prestart == YES){
      Particles_Restart(&runtime, &data, cmd_line.nrestart, grd);
    }
    #endif
  }else if (cmd_line.h5restart == YES){
    RestartFromFile (&data, &runtime, cmd_line.nrestart, DBL_H5_OUTPUT, grd);
  }

/* --------------------------------------------
   0f.  Initialize some the function required for
     gravity solver and multigrid solver.
     This is done before initial output, such that
     the initial phi can be written
   --------------------------------------------*/
   
  #if (SELF_GRAV || SOLVE_POISSON || \
      ((PARTICLES == PARTICLES_SINK) && \
      ((ACTIVE_SINK && GAS_TO_SINK_FORCE) || \
      (SINK_TYPE == CLUSTER))))
    if (SELF_GRAV){
      if (DIMENSIONS != 3 || GEOMETRY != CARTESIAN){
        print("Error: Self-gravity works only in 3D cartesian geometry.\n");
        QUIT_PLUTO(1);
      }
    }
    
    /* Set Gpot array to zero */
    ResetArray3D(data.Gpot, NX1_TOT, NX2_TOT, NX3_TOT, double);
    /* Initialize gravity solver */
    InitializeGravitySolver(grd);
    
    /* to store the density temporarily */
    double ***rho_tmp = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    memcpy(rho_tmp[0][0], data.Vc[RHO][0][0], NX1_TOT*NX2_TOT*NX3_TOT*sizeof(double));
    
    /* if DUST_FLUID is activated and dust self-gravity 
       is on add dust density to rho_tmp array */
    #if DUST_FLUID
      #if DUST_SELF_GRAV
        TOT_LOOP(k,j,i) rho_tmp[k][j][i] += data.Vc[RHO_D][k][j][i];
      #endif
    #endif
    
    #if (!defined GRAV_SOLVER || GRAV_SOLVER == MULTIGRID)
      if (g_time >= g_GravityStartTime){ /* solver only when g_time is greater
                                            than g_GravityStartTime */
        if (g_mg_levels[0].grid->uniform){ /* if grid is uniform globally */
          MultigridSolver(rho_tmp, data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
        }else{ /* for non-unoform grid */
          MultigridSolverNU(rho_tmp, data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
        }
      }
    #else
      MGGrid *grid = MakeSingleGrid(grd);
      if (g_time >= g_GravityStartTime){
        SingleGridSolver(rho_tmp, data.Gpot, grd, g_sg_grid, g_poisson_tol);
      }
    #endif
  #endif
  
  /* Calculate the gravitational acceleration from the 
     potential if self-gravity is activated or GAS_TO_SINK_FORCE is YES */
  #if (SELF_GRAV || \
       ((PARTICLES == PARTICLES_SINK) && \
       (ACTIVE_SINK && GAS_TO_SINK_FORCE)))
    CalculateGravAcceleration(&data, grd);
  #endif

  /* If SINK_TO_GAS_FORCE is activated, calculate the gravitational
     acceleration due to the particles at each cell of the grid */
  #if PARTICLES == PARTICLES_SINK
    #if (ACTIVE_SINK && SINK_TO_GAS_FORCE)
      CalculateSinkToGasAcceleration(&data, grd);
    #endif
  #endif

/* --------------------------------------------------------
   0g. If not restart, write initial condition to disk.
   ------------------------------------------------------- */  
  
  if ((cmd_line.write == YES)   &&
      (cmd_line.restart == YES) &&
      (cmd_line.h5restart == YES)){
    CheckForOutput   (&data, &runtime, tbeg, grd);
    CheckForAnalysis (&data, &runtime, grd);
  }

  if (cmd_line.maxsteps == 0) last_step = 1;
  print ("> Starting computation... \n\n");

/* =====================================================================
   1.  M A I N      L O O P      S T A R T S      H E R E
   ===================================================================== */

  LogFileFlush();
  while (!last_step){

    #if SHOW_TIMING
    clock_beg = clock();
    #endif

  /* --------------------------------------------------
     1a. Solve the gravitational potential at 
         the begining of every time step.
     -------------------------------------------------- */    
    
    #if (SELF_GRAV || \
         ((PARTICLES == PARTICLES_SINK) && \
          ((ACTIVE_SINK && GAS_TO_SINK_FORCE)|| \
          (SINK_TYPE == CLUSTER))))
      #if (!SOLVE_AT_SUBSTEPS)
      
        memcpy(rho_tmp[0][0], data.Vc[RHO][0][0], NX1_TOT*NX2_TOT*NX3_TOT*sizeof(double));
        #if DUST_FLUID
          #if DUST_SELF_GRAV
            TOT_LOOP(k,j,i) rho_tmp[k][j][i] += data.Vc[RHO_D][k][j][i];
          #endif
        #endif

        /* solve for gravitational potential */
        #if (!defined GRAV_SOLVER || GRAV_SOLVER == MULTIGRID)
          if (g_time >= g_GravityStartTime){
            if (g_mg_levels[0].grid->uniform){
              MultigridSolver(rho_tmp, data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
            }else{
              MultigridSolverNU(rho_tmp, data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
            }
          }
        #else
          if (g_time >= g_GravityStartTime){
            SingleGridSolver(rho_tmp, data.Gpot, grd, g_sg_grid, g_poisson_tol);
          }
        #endif
        /* Calculate the gravitational acceleration from the potential */
        CalculateGravAcceleration(&data, grd);
      #endif
    #endif

  /* ------------------------------------------------------
     1b. Check if this is the last integration step:
         - final tstop has been reached: adjust time step
         - or max number of steps has been reached
     ------------------------------------------------------ */

    if ((g_time + g_dt) >= runtime.tstop*(1.0 - 1.e-8)) {
      g_dt      = (runtime.tstop - g_time);
      last_step = 1;
    }
    if (g_stepNumber == cmd_line.maxsteps && cmd_line.maxsteps >= 0) {
      last_step = 1;
    }

  /* ------------------------------------------------------
     1c. Update log file
     ------------------------------------------------------ */

    if (g_stepNumber%runtime.log_freq == 0) {
      OutputLogPre(&data, &Dts, &runtime, grd);
    }

  /* -----------------------------------------------------
     1d. Check for when to solve the gravitational potential 
         when SOLVE_POISSON == TRUE
     ----------------------------------------------------- */

    #if (SOLVE_POISSON == YES)
      int solve_potential = 0;
      if (!first_step && cmd_line.write){
        if (!last_step){
          solve_potential = CheckForPotentialSolution(&runtime, tbeg, grd);
        }
      }

      if (solve_potential == 1){
        print("solving gravitational potential..\n");
        
        #if (!defined GRAV_SOLVER || GRAV_SOLVER == MULTIGRID)
          if (g_mg_levels[0].grid->uniform){
            MultigridSolver(data.Vc[RHO],data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
          }else{
            MultigridSolverNU(data.Vc[RHO],data.Gpot, grd, g_mg_levels, g_mg_nlevel, g_poisson_tol);
          }
        #else
          SingleGridSolver(data.Vc[RHO], data.Gpot, grd, g_sg_grid, g_poisson_tol);
        #endif
        solve_potential = 0;
      }
    #endif

  /* ----------------------------------------------------
     1e. Check if it's time to write or perform analysis
     ---------------------------------------------------- */

    if (!first_step && cmd_line.write) {
      if (!last_step) CheckForOutput  (&data, &runtime, tbeg, grd);
      CheckForAnalysis(&data, &runtime, grd);
    }

  /* ----------------------------------------------------
     1f. Advance solution array by a single time step
         g_dt = dt(n). After this step U^n -> U^{n+1}
     ---------------------------------------------------- */

    if (cmd_line.jet != -1) SetJetDomain (&data, cmd_line.jet, runtime.log_freq, grd);
    {
       int i,j,k;
       TOT_LOOP(k,j,i) data.flag[k][j][i] = 0;
    }
    #if FAILSAFE == NO
    err = Integrate (&data, &Dts, grd);
    #elif FAILSAFE == YES
    FailSafe (&data, &Dts, grd);
    #endif

    if (cmd_line.jet != -1) UnsetJetDomain (&data, cmd_line.jet, grd);

  /* ----------------------------------------------------
     1g. Integration didn't go through. Step must
         be redone from previously saved solution.
     ---------------------------------------------------- */
/*
    if (err != 0){
      printLog ("! Step failed. Re-trying\n");
      zones with problems must be tagged with MINMOD_FLAG and HLL_FLAG
      time step should be halved
      GET_SOL(&data);
    }
*/

  /* ------------------------------------------------------
     1h. Global MPI reduction operations
     ------------------------------------------------------ */

    #ifdef PARALLEL
    MPI_Allreduce (&g_maxMach, &scrh, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    g_maxMach = scrh;

    MPI_Allreduce (&g_maxRiemannIter, &nv, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    g_maxRiemannIter = nv;

    #if PHYSICS == ResRMHD
    MPI_Allreduce (&g_maxIMEXIter, &nv, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    g_maxIMEXIter = nv;
    #endif
    #endif

    if (g_stepNumber%runtime.log_freq == 0) {
      OutputLogPost(&data, &Dts, &runtime, grd);
      LogFileFlush();
    }

  /* ----------------------------------------------------
     1i. Increment time, t(n+1) = t(n) + dt(n)
     ---------------------------------------------------- */

    g_time += g_dt;

    #if SHOW_TIMING
    clock_end = clock();
    if (g_stepNumber%runtime.log_freq == 0) {
      scrh = (double)(clock_end - clock_beg)/CLOCKS_PER_SEC;
      print ("%s [clock (total)         = %f (s)]\n",IndentString(), scrh);
      print ("%s [clock (AdvanceStep()) = %f (s)]\n",IndentString(),Dts.clock_hyp);
      #if PARTICLES
      print ("%s [clock (particles)     = %f (s)]\n",IndentString(),Dts.clock_particles);
      #endif
    }
    #endif

  /* ------------------------------------------------------
     1j. Get next time step dt(n+1).
         Do it every two steps if cooling or dimensional
         splitting are used.
     ------------------------------------------------------ */

    #if (COOLING == NO)
    g_dt = NextTimeStep(&Dts, &runtime, grd);
    #elif (COOLING != NO && PARTICLES == PARTICLES_SINK)
    g_dt = NextTimeStep(&Dts, &runtime, grd);    
    #else
    if (g_stepNumber%2 == 1) g_dt = NextTimeStep(&Dts, &runtime, grd);
    #endif

    g_stepNumber++;
    first_step = 0;
  }

/* =====================================================================
          M A I N       L O O P      E N D S       H E R E
   ===================================================================== */

  /*  Prevent double output when maxsteps == 0 */
  if ((cmd_line.write) && !(cmd_line.maxsteps == 0)){
    CheckForOutput (&data, &runtime, tbeg, grd);
    CheckForAnalysis (&data, &runtime, grd);
  }

  #ifdef PARALLEL
  MPI_Barrier (MPI_COMM_WORLD);
  print ("\n> Total allocated memory  %6.2f Mb (proc #%d)\n",
            (float)g_usedMemory/1.e6,prank);
  MPI_Barrier (MPI_COMM_WORLD);
  #else
  print  ("\n> Total allocated memory  %6.2f Mb\n",(float)g_usedMemory/1.e6);
  #endif

  time(&tend);
  g_dt = difftime(tend, tbeg);
  print ("> Elapsed time             %s\n", TotalExecutionTime(g_dt));

  /*  Check if stepNumber = 0.
   *  Prevent NaN printLog at maxsteps = 0 */
  if (g_stepNumber > 0)
      print ("> Average time/step       %10.2e  (sec)  \n",
                 difftime(tend,tbeg)/(double)g_stepNumber);
  else print ("> Average time/step       %10.2e  (sec)  \n",difftime(tend,tbeg));

  print ("> Local time                %s",asctime(localtime(&tend)));
  print ("> Done\n");

  FreeArray4D ((void *) data.Vc);

  /* Free multigrid related memory */
  #if (SELF_GRAV || SOLVE_POISSON || \
      ((PARTICLES == PARTICLES_SINK) && \
      ((ACTIVE_SINK && GAS_TO_SINK_FORCE)|| \
      (SINK_TYPE == CLUSTER))))
      
    #if (!defined GRAV_SOLVER || GRAV_SOLVER == MULTIGRID)
      int l;
      for (l=0; l<g_mg_nlevel; l++) FreeLevelInfo(g_mg_levels[l]);
    #endif
    FreeArray3D((void ***) rho_tmp);
  #endif
  
  #ifdef PARALLEL
  LogFileClose();
  MPI_Barrier (MPI_COMM_WORLD);
  AL_Finalize ();
  #endif

  return 0;
}

/* ********************************************************************* */
int Integrate (Data *d, timeStep *Dts, Grid *grid)
/*!
 * Advance equations by a single time-step.
 *
 * \param  d      pointer to PLUTO Data structure;
 * \param  Dts    pointer to time Step structure;
 * \param  grid   pointer to grid structure.
 *
 * \return An integer giving success / failure (development).
 *
 *********************************************************************** */
{
  int  idim, err = 0;
  int  i,j,k;

/* --------------------------------------------------------
   1. Initialize global variables, reset coefficients
   -------------------------------------------------------- */

  g_maxMach        = 0.0;
  g_maxRiemannIter = 0;
  g_maxRootIter    = 0;

  #if COOLING != NO
  if ((g_stepNumber-1)%2 == 1){
  #endif
  DIM_LOOP(idim) Dts->cmax[idim] = 0.0;
  Dts->invDt_hyp       = 0.0;
  Dts->invDt_par       = 0.5e-38;
  Dts->dt_cool         = 1.e38;
  Dts->invDt_grav      = 0.5e-38;
  #if COOLING != NO
  }
  #endif

/* --------------------------------------------------------
   2. Integrate particles when t >= tfreeze
   -------------------------------------------------------- */

#if PARTICLES
  if (g_time >= RuntimeGet()->tfreeze) {
    double dl_min;

    Dts->invDt_hyp = MAX(Dts->invDt_hyp, 1.e-38); /* Avoid division by zero */
    #if PHYSICS == RMHD || PHYSICS == ResRMHD
/*
    DIM_EXPAND(dl_min = grid->dl_min[IDIR];              ,
               dl_min = MIN(dl_min, grid->dl_min[JDIR]); ,
               dl_min = MIN(dl_min, grid->dl_min[KDIR]);)
*/
    #endif

    #if PARTICLES == PARTICLES_CR
    Particles_CR_Update (d, Dts, g_dt, grid);
    #elif PARTICLES == PARTICLES_DUST
    Particles_Dust_Update (d, Dts, g_dt, grid);
    #elif PARTICLES == PARTICLES_LP
    #if TIME_STEPPING == RK2
    g_intStage = 1;
    Particles_LP_Update (d, Dts, g_dt, grid);
    g_intStage = 2;
    Particles_LP_Update (d, Dts, g_dt, grid);
    #elif TIME_STEPPING == RK3
    g_intStage = 1;
    Particles_LP_Update (d, Dts, g_dt, grid);
    g_intStage = 2;
    Particles_LP_Update (d, Dts, g_dt, grid);
    g_intStage = 3;
    Particles_LP_Update (d, Dts, g_dt, grid);
    #endif
    #elif PARTICLES == PARTICLES_SINK
    Particles_Sink_Update(d, Dts, g_dt, grid);
    #endif
    return 0;
  }
#endif

/* --------------------------------------------------------
   3. Initialize max propagation speed in Dedner's approach
   -------------------------------------------------------- */

#ifdef GLM_MHD  /* -- initialize glm_ch -- */
  GLM_Init (d, Dts, grid);
  GLM_Source (d, 0.5*g_dt, grid);
#endif

/* --------------------------------------------------------
   3. Perform Strang Splitting between hydro and source
   -------------------------------------------------------- */

  #ifdef FARGO
  FARGO_AverageVelocity(d, grid);
  #endif
  
  #if (RADIATION_NR || (COOLING != NO && PARTICLES == PARTICLES_SINK)) 
    // Source step dt/2 -> Hydro step dt -> Source step dt/2
    SplitSource (d, 0.5*g_dt, Dts, grid);
    err = AdvanceStep (d, Dts, grid);
    SplitSource (d, 0.5*g_dt, Dts, grid);
    
    // Update particles when cooling isa ctivated
    #if (COOLING != NO && PARTICLES == PARTICLES_SINK)
    Particles_Sink_Update(d, Dts, g_dt, grid);  
    #endif
  #else // Source step dt -> Hydro step dt -> Hydro step dt -> Source step dt
  if ((g_stepNumber%2) == 0){
    err = AdvanceStep (d, Dts, grid);
    SplitSource (d, g_dt, Dts, grid);
  }else{
    SplitSource (d, g_dt, Dts, grid);
    err = AdvanceStep (d, Dts, grid);
  }
  #endif

/* --------------------------------------------------------
   5. Half step for GLM_Source
   -------------------------------------------------------- */

#ifdef GLM_MHD  /* -- GLM source for dt/2 -- */
  GLM_Source (d, 0.5*g_dt, grid);
#endif

  return err; /* -- ok, step achieved -- */
}

/* ********************************************************************* */
char *TotalExecutionTime (double dt)
/*!
 *
 *   convert a floating-point variable (dt, in seconds) to a string
 *   displaying days:hours:minutes:seconds
 *
 *********************************************************************** */
{
  static char c[128];
  int days, hours, mins, secs;

  days  = (int) (dt/86400.0);
  hours = (int) ((dt - 86400.0*days)/3600.0);
  mins  = (int) ((dt - 86400.0*days - 3600.0*hours)/60.);
  secs  = (int) (dt - 86400.0*days - 3600.0*hours - 60.0*mins);

  sprintf (c, " %dd:%dh:%dm:%ds", days,hours, mins, secs);
  return (c);
}

/* ********************************************************************* */
double NextTimeStep (timeStep *Dts, Runtime *runtime, Grid *grid)
/*!
 * Compute and return the time step for the next time level
 * using the information from the previous integration
 * (Dts->invDt_hyp and Dts->invDt_par).
 *
 * \param [in] Dts    pointer to the timeStep structure
 * \param [in] runtime    pointer to the Runtime structure
 * \param [in] grid   pointer to array of Grid structures
 *
 * \return The time step for next time level
 *********************************************************************** */
{
  int    idim;
  double dt_hyp, dt_par, dt_particles, dtnext, dt_grav;
  double scrh;
  double dxmin;
  double xloc, xglob;

/* --------------------------------------------------------
   1. Take the maximum of invDt_hyp, invDt_par, etc...
      across all processors
   -------------------------------------------------------- */

#ifdef PARALLEL
  xloc = Dts->invDt_hyp;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Dts->invDt_hyp = xglob;
  #if (PARABOLIC_FLUX != NO)
  xloc = Dts->invDt_par;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Dts->invDt_par = xglob;
  #endif
  #if COOLING != NO
  xloc = Dts->dt_cool;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  Dts->dt_cool = xglob;
  #endif
  #if SELF_GRAV
  xloc = Dts->invDt_grav;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Dts->invDt_grav = xglob;
  #endif  
  #if PARTICLES
  xloc = Dts->invDt_particles;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Dts->invDt_particles = xglob;

  xloc = Dts->omega_particles;
  MPI_Allreduce (&xloc, &xglob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  Dts->omega_particles = xglob;
  #endif
#endif

/* --------------------------------------------------------
   2a. Show the time step ratios between the actual g_dt
      and the advection, diffusion and cooling time scales.
   -------------------------------------------------------- */

#if SHOW_TIME_STEPS == YES
  if (g_stepNumber%runtime->log_freq == 0) {
    char *str = IndentString();
    print ("%s [dt(hyp)          = cfl x %10.4e]\n",str, 1.0/Dts->invDt_hyp);
    #if PARABOLIC_FLUX != NO
    print ("%s [dt(par)          = cfl x %10.4e]\n",str, 1.0/(2.0*Dts->invDt_par));
    #endif
    #if COOLING != NO
    print ("%s [dt(cool)         =       %10.4e]\n",str, Dts->dt_cool);
    #endif
    #if SELF_GRAV
    print ("%s [dt(grav)]        = cfl x %10.4e]\n",str, 1.0/Dts->invDt_grav);
    #endif    
    #if PARTICLES
    print ("%s [dt   (particles) =       %10.4e]\n",str, 1.0/Dts->invDt_particles);
    #if PARTICLES == PARTICLES_CR
    print ("%s [1/omL(particles) =       %10.4e]\n",str, 1.0/Dts->omega_particles);
    #endif
    #endif
  }
#endif

/* ----------------------------------------------------------
   2b. Show time-step info on the screen while running is parallel mode
   ----------------------------------------------------------*/

#if SHOW_TO_SCREEN
#ifdef PARALLEL
  if (prank==0){

    printf ("step:%ld; t = %10.4e; dt = %10.4e; %3.1f %%| dt_hyp = %10.4e;   ",
            g_stepNumber, g_time, g_dt, 100.0*g_time/runtime->tstop, runtime->cfl/Dts->invDt_hyp);
    #if PARABOLIC_FLUX != NO
    printf ("dt_par = %10.4e;   ",runtime->cfl_par/(2.0*Dts->invDt_par));
    #endif
    #if COOLING != NO
    printf ("dt_cool = %10.4e;   ",Dts->dt_cool);
    #endif
    #if SELF_GRAV
    printf ("dt_grav = %10.4e;    ",runtime->cfl_grav/Dts->invDt_grav);
    #endif
    #if PARTICLES
    printf ("dt_part = %10.4e;    ",1.0/Dts->invDt_particles);
    #endif
    printf("\n");
    char *str = IndentString();      
    printf ("%s [Mach = %f]\n", str, g_maxMach);
  }
#endif
#endif

/* --------------------------------------------------------
   3. Compute hyperbolic (htydro) time step
   -------------------------------------------------------- */

#if (PARABOLIC_FLUX & EXPLICIT)
  dt_hyp  = 1.0/(Dts->invDt_hyp + 2.0*Dts->invDt_par);
#else
  dt_hyp  = 1.0/Dts->invDt_hyp;
#endif

  dt_hyp *= runtime->cfl;
  dtnext  = dt_hyp;

/* --------------------------------------------------------
   4. For GLM-MHD recompute maximum propagation speed from
      dtnext and update glm_ch.
      However, for the first time, glm_ch is recomputed
      using GLM_Init().
      Note: in the case of relativistic flows, glm_ch
      can become less than 1 (when cfast << 1) allowing
      larger time steps to be taken.
   -------------------------------------------------------- */

#ifdef GLM_MHD
  dxmin = grid->dl_min[IDIR];
  DIM_LOOP(idim){ /*  Min cell length   */
    dxmin = MIN(dxmin, grid->dl_min[idim]);
  }
  #if PHYSICS != ResRMHD
  glm_ch = runtime->cfl*dxmin/dtnext;
  #endif
#endif

/* --------------------------------------------------------
   5. With STS-like methods, the ratio between advection
      (full) and parabolic time steps should not exceed
      runtime->rmax_par.
   -------------------------------------------------------- */

#if (PARABOLIC_FLUX & SUPER_TIME_STEPPING) || \
    (PARABOLIC_FLUX & RK_LEGENDRE)
   dt_par  = runtime->cfl_par/(2.0*Dts->invDt_par);
   dtnext *= MIN(1.0, runtime->rmax_par/(dt_hyp/dt_par));
#endif

/* --------------------------------------------------------
   6. Compute Cooling time step
   -------------------------------------------------------- */

#if COOLING != NO
  #if OFF_COOLING_DT != YES
    dtnext = MIN(dtnext, Dts->dt_cool);
  #endif
#endif

/* ------------------------------------------------------
  7. Limit time step due to gravitational acceleration
  ------------------------------------------------------- */
  
#if SELF_GRAV
  dt_grav = runtime->cfl_grav/Dts->invDt_grav;
  #if OFF_GRAVITY_DT != YES
    dtnext = MIN(dtnext, dt_grav);
  #endif
#endif

/* --------------------------------------------------------
   8. Limit time step due to particles
      (only if PARTICLES_CR_NSUB > 0)
   -------------------------------------------------------- */

#if PARTICLES != NO
  #if (PARTICLES == PARTICLES_CR) && (PARTICLES_CR_NSUB > 0)
  Dts->invDt_particles = MAX(Dts->invDt_particles, Dts->omega_particles);
  dt_particles = PARTICLES_CR_NSUB/Dts->invDt_particles;
  dtnext       = MIN(dtnext, dt_particles);
  #elif PARTICLES == PARTICLES_DUST
  dt_particles = 1.0/Dts->invDt_particles;
  dtnext       = MIN(dtnext, dt_particles);
  #elif PARTICLES == PARTICLES_SINK
  dt_particles = 1.0/Dts->invDt_particles;
  dtnext       = MIN(dtnext, dt_particles);
  #endif
#endif

/* --------------------------------------------------------
   9. Allow time step to increase at most by a factor
      runtime->cfl_max_var.
      Quit if dt gets too small, issue a warning if
      first_dt has been overestimated.
   -------------------------------------------------------- */

  dtnext = MIN(dtnext, runtime->cfl_max_var*g_dt);

  if (dtnext < runtime->first_dt*1.e-9){
    char *str = IndentString();
    print ("! NextTimeStep(): dt is too small (%12.6e).\n", dtnext);
    print ("! %s [dt(adv)       = cfl x %10.4e]\n",str, 1.0/Dts->invDt_hyp);
    print ("! %s [dt(par)       = cfl x %10.4e]\n",str, 1.0/(2.0*Dts->invDt_par));
    print ("! %s [dt(cool)      =       %10.4e]\n",str, Dts->dt_cool);
    #if SELF_GRAV
    print ("! %s [dt(grav)      = cfl x %10.4e]\n",str, 1.0/Dts->invDt_grav);
    #endif    
    #if PARTICLES != NO
    print ("! %s [dt(particles) =       %10.4e]\n",str, 1.0/Dts->invDt_particles);
    #endif
    print ("! Cannot continue.\n");
    QUIT_PLUTO(1);
  }

  if (g_stepNumber <= 1 && (runtime->first_dt > dtnext/runtime->cfl)){
    print ("! NextTimeStep(): initial dt exceeds stability limit\n");
  }

/* --------------------------------------------------------
   10. Setting cfl_max_var to 1.0 will force the time
      step to be fixed, regardless of any stability issue.
      Beware !!
   -------------------------------------------------------- */

  if (runtime->cfl_max_var == 1.0) return g_dt;
  return(dtnext);
}

/* ********************************************************************* */
void CheckForOutput (Data *d, Runtime *runtime, time_t t0, Grid *grid)
/*!
 *  Check if file output has to be performed.
 *
 *********************************************************************** */
{
  static int first_call = 1;
  int    n, check_dt, check_dn, check_dclock;
  int    first_step     = (g_stepNumber == 0 ? 1:0);
  int    last_step      = (fabs(g_time-runtime->tstop) < 1.e-12 ? 1:0);
  int    restart_update = 0;
  double dtime[MAX_OUTPUT_TYPES];
  static time_t tbeg[MAX_OUTPUT_TYPES], tend;
  Output *output;

/* ----------------------------------------------
   0. Initialize
   ---------------------------------------------- */

  if (first_call) for (n = 0; n < MAX_OUTPUT_TYPES; n++) tbeg[n] = t0;

  time (&tend);

  for (n = 0; n < MAX_OUTPUT_TYPES; n++) dtime[n] = difftime(tend, tbeg[n]);
#ifdef PARALLEL
  MPI_Bcast(dtime, MAX_OUTPUT_TYPES, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

/* --------------------------------------------------------
   1. Start main loop on outputs
   -------------------------------------------------------- */

  for (n = 0; n < MAX_OUTPUT_TYPES; n++){
    output = runtime->output + n;
    check_dt = check_dn = check_dclock = 0;

  /* ----------------------------------------------------
     1a. Enable writing if  t(n) < t(write) < t(n+1)
     ---------------------------------------------------- */

    if (output->dt > 0.0){
      check_dt = (int) ((g_time+g_dt)/output->dt) - (int)(g_time/output->dt);
      check_dt = check_dt || first_step || last_step;
    }

  /* ----------------------------------------------------
     1b. Enable writing if current step is an integer
         multiple of output interval
     ---------------------------------------------------- */

    if (output->dn > 0){
      check_dn = (g_stepNumber%output->dn) == 0;
      check_dn = check_dn || first_step || last_step;
    }

  /* ----------------------------------------------------
     1c. Enable writing if clock time has been reached
     ---------------------------------------------------- */

    if (output->dclock > 0.0){
      if (dtime[n] >= output->dclock) {
        check_dclock = 1;
        tbeg[n] = tend;
      }else{
        check_dclock = 0;
      }
      check_dclock = check_dclock || first_step || last_step;
    }

  /* -- if any of the previous is true dump data to disk -- */

    if (check_dt || check_dn || check_dclock) {

      #if PARTICLES
      if (  output->type == PARTICLES_DBL_OUTPUT
         || output->type == PARTICLES_FLT_OUTPUT
         || output->type == PARTICLES_VTK_OUTPUT
         || output->type == PARTICLES_TAB_OUTPUT
         || output->type == PARTICLES_HDF5_OUTPUT){
        Particles_WriteData(d, output, grid);
      } else
      #endif
      WriteData(d, output, grid);

    /* ----------------------------------------------------------
        save the file number of the dbl and dbl.h5 output format
        for writing restart.out once we exit the loop.
       ---------------------------------------------------------- */

      if ((output->type == DBL_OUTPUT) ||
          (output->type == DBL_H5_OUTPUT)) restart_update = 1;
    }
  }

/* -------------------------------------------------------
   2. Dump restart information if required

      Note that if both dbl and dbl.h5 formats are used,
      bookeeping is done using dbl format.
   ------------------------------------------------------- */

  if (restart_update) RestartDump (runtime);

  first_call = 0;
}

/* ******************************************************************** */
void CheckForAnalysis (Data *d, Runtime *runtime, Grid *grid)
/*
 *
 * PURPOSE
 *
 *   Check if Analysis needs to be called
 *
 ********************************************************************** */
{
  int check_dt, check_dn;
  double t, tnext;

  t     = g_time;
  tnext = t + g_dt;
  check_dt = (int) (tnext/runtime->anl_dt) - (int)(t/runtime->anl_dt);
  check_dt = check_dt || g_stepNumber == 0 || fabs(t - runtime->tstop) < 1.e-9;
  check_dt = check_dt && (runtime->anl_dt > 0.0);

  check_dn = (g_stepNumber%runtime->anl_dn) == 0;
  check_dn = check_dn && (runtime->anl_dn > 0);

  if (check_dt || check_dn) Analysis (d, grid);
}

/* ******************************************************************** */
int CheckForPotentialSolution(Runtime *runtime, time_t t0, Grid *grid)
/*!
 *
 * PURPOSE
 *
 * Check if gravitational potential needs to be solve before output.
 * Only when SOLVE_POISSON is activated  
 *
 ********************************************************************** */
{
  static int first_call = 1;
  int    n, check_dt, check_dn, check_dclock;
  int    first_step     = (g_stepNumber == 0 ? 1:0);
  int    last_step      = (fabs(g_time-runtime->tstop) < 1.e-12 ? 1:0);
  int    restart_update = 0;
  double dtime[MAX_OUTPUT_TYPES];
  static time_t tbeg[MAX_OUTPUT_TYPES], tend;
  Output *output;

  int solve_potential = 0;

/* ----------------------------------------------
   0. Initialize
   ---------------------------------------------- */

  if (first_call) for (n = 0; n < MAX_OUTPUT_TYPES; n++) tbeg[n] = t0;

  time (&tend);

  for (n = 0; n < MAX_OUTPUT_TYPES; n++) dtime[n] = difftime(tend, tbeg[n]);
#ifdef PARALLEL
  MPI_Bcast(dtime, MAX_OUTPUT_TYPES, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
  
/* --------------------------------------------------------
   1. Start main loop on outputs
   -------------------------------------------------------- */

  for (n = 0; n < MAX_OUTPUT_TYPES; n++){
    output = runtime->output + n;    
    check_dt = check_dn = check_dclock = 0; 

  /* ----------------------------------------------------
     1a. Enable solving for potential if  t(n) < t(write) < t(n+1)
     ---------------------------------------------------- */

    if (output->dt > 0.0){
      check_dt = (int) ((g_time+g_dt)/output->dt) - (int)(g_time/output->dt);
      check_dt = check_dt || first_step || last_step;
    }   

  /* ----------------------------------------------------
     1b. Enable solving for potential if current step is an integer
         multiple of output interval
     ---------------------------------------------------- */

    if (output->dn > 0){
      check_dn = (g_stepNumber%output->dn) == 0;
      check_dn = check_dn || first_step || last_step;
    }

  /* ----------------------------------------------------
     1c. Enable solving for potential if clock time has been reached
     ---------------------------------------------------- */

    if (output->dclock > 0.0){
      if (dtime[n] >= output->dclock) {
        check_dclock = 1;
        tbeg[n] = tend;
      }else{ 
        check_dclock = 0;
      }
      check_dclock = check_dclock || first_step || last_step;
    }

  /* -- if any of the previous is true solve potential -- */

    if (check_dt || check_dn || check_dclock) { 
      solve_potential = 1;
    }
  }

  first_call = 0;

  return solve_potential;

}
