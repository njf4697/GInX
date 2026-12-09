/**
 * \file RaytracingEvolution.cxx
 * 
 * \brief File containing all thorn's scheduled functions
 *
 * This file includes the definitions of the thorn's scheduled functions. This
 * includes the set up, evolution, output particle data and the data clean up.
 * These functions are very similar to the functions found in 
 * \ref ParticlesEvolution.cxx, but with slight differences to
 * accomodate raytracing.
 * 
 * \see schedule.ccl
 * \see RaytracingContainer
 * \see evolve_kn()
 */
#include "RaytracingContainer.hxx"
#include <driver.hxx>

using ParticleData = RaytracingX::RaytracingPhotonsData;
using PC = RaytracingX::RaytracingParticlesContainer<ParticleData>;

//global variables used by methods
std::vector<std::unique_ptr<PC>> r_photons;
PhotonBounds bounds;
PhotonBounds grid_bounds;
bool camera_out_of_bounds;
bool camera_out_of_grid;
CCTK_REAL coarse_dt;

/**
 * \brief Check certain parameters for validity
 * 
 * Checks to make sure the simulation uses three dimensions and that there are an appropriate 
 * number of ghost zones.
 */
extern "C" void CheckParamaters(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    VERBOSE_START("CheckParamaters")

    //check number of dimensions
    assert(cctk_dim == 3);

    //ensure backwards-in-time evolution
    assert(cctk_delta_time <= 0);

    //check there's an appropriate amount of ghost zones for the interpolation
    int gz[3];
    CCTK_GroupnghostzonesVN(cctkGH, 3, gz, "ADMBaseX::alp");
    assert(MIN(MIN(gz[0], gz[1]), gz[2]) >= 3 && "RaytracingX requires ghost zone size of 3");

    //initialize scalars
    *num_photons = 0;
    *num_photons_out_of_bounds = 0;
    *RX_time = 0.0;
    *RX_t0 = 0.0;
    *RX_dt = 0.0;

    VVERBOSE_END("CheckParamaters")
}

/**
 * \brief Check camera validity and do appropriate calculations for the extended camera if applicable
 * 
 * If \ref extended_camera is false, then this routine checks that the camera is inside the grid bounds.
 * Otherwise, if the camera is inside the grid bounds but not the specified bounds, the particle dt is set
 * to the coarse value (see \ref coarse_dtfac) until all particles are within the specified bounds. If the 
 * camera is outside grid bounds, use flat metric to accelerate particles into grid bounds, then do the 
 * coarse value. The grid bounds shrinks by 3*ghost_size so that the interpolation is always interior to the grid.
 * 
 * \see PhotonBounds
 * \see get_starting_time()
 */
extern "C" void CheckCamera(CCTK_ARGUMENTS)
{ 
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("CheckCamera")

    //for each patch belonging to the current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        //get the patch information
        const auto &patchdata = CarpetX::ghext->patchdata.at(patch);

        //get global grid bounds
        const auto plo0 = patchdata.amrcore->Geom(0).ProbLoArray(); //lower
        const auto phi0 = patchdata.amrcore->Geom(0).ProbHiArray(); //upper

        //get dx based on refinement level
        const auto dx0 = patchdata.amrcore->Geom(0).CellSizeArray();

        //get coarse dt for extended camera
        coarse_dt = coarse_dtfac * MIN(dx0[0], MIN(dx0[1], dx0[2]));

        //get grid bounds (removes ghost zones from border to make sure interpolation doesn't read out of bounds and the stencil works properly)
        grid_bounds.set_xmin(plo0[0] + 3*dx0[0]);
        grid_bounds.set_ymin(plo0[1] + 3*dx0[1]);
        grid_bounds.set_zmin(plo0[2] + 3*dx0[2]);
        grid_bounds.set_xmax(phi0[0] - 3*dx0[0]);
        grid_bounds.set_ymax(phi0[1] - 3*dx0[1]);
        grid_bounds.set_zmax(phi0[2] - 3*dx0[2]);

        camera_out_of_grid = isOutOfBounds(camera_pos, grid_bounds.get());

        //set custom bounds if applicable
        bounds.set_xmin(use_custom_bounds ? MAX(grid_bounds.get_xmin(), photon_xmin) : grid_bounds.get_xmin());
        bounds.set_ymin(use_custom_bounds ? MAX(grid_bounds.get_ymin(), photon_ymin) : grid_bounds.get_ymin());
        bounds.set_zmin(use_custom_bounds ? MAX(grid_bounds.get_zmin(), photon_zmin) : grid_bounds.get_zmin());
        bounds.set_xmax(use_custom_bounds ? MIN(grid_bounds.get_xmax(), photon_xmax) : grid_bounds.get_xmax());
        bounds.set_ymax(use_custom_bounds ? MIN(grid_bounds.get_ymax(), photon_ymax) : grid_bounds.get_ymax());
        bounds.set_zmax(use_custom_bounds ? MIN(grid_bounds.get_zmax(), photon_zmax) : grid_bounds.get_zmax());

        if (use_custom_bounds)
        {
            assert(photon_xmin < photon_xmax);
            assert(photon_ymin < photon_ymax);
            assert(photon_zmin < photon_zmax);
        }
    
        camera_out_of_bounds = isOutOfBounds(camera_pos, bounds.get());

        //check camera parameters
        if (camera_out_of_bounds && !extended_camera)
        {
          CCTK_VERROR("Camera must be between (%f, %f, %f) and (%f, %f, %f).", bounds.get_xmin(), bounds.get_ymin(), bounds.get_zmin(), bounds.get_xmax(), bounds.get_ymax(), bounds.get_zmax());
        }
        if (camera_out_of_bounds && !camera_out_of_grid)
        {
          CCTK_VWARN(1,"Camera inside grid but outside specified bounds. Using coarse dt until all particles are inside specified bounds");
        }
    }

    //if !extended_camera, camera_out_of_grid and camera_out_of_bounds will be true
    //find the time it will take for particles to accelerate to grid bounds
    if (camera_out_of_grid && !fast_light)
    {
      *RX_time = -get_starting_time(CCTK_PASS_CTOC, grid_bounds); //errors if not pointing in correct direction
    }
    if (camera_out_of_bounds)
    {
      check_camera_direction(CCTK_PASS_CTOC, bounds); //errors if not pointing in correct direction
    }

    VVERBOSE_END("CheckCamera")
}

/**
 * \brief Initializes particles
 * 
 * Calls \ref camera_initializer() (itself a wrapper
 * around \ref fill_photon_data_standard_camera() and
 * \ref fill_photon_data_camera_out_of_grid()) via \ref initialize() 
 * from \ref BaseParticlesContainer to initialize particles
 * in each particle container. 
 * 
 * \see setup_camera_initializer_reals()
 * \see setup_camera_initializer_ints()
 * \see get_starting_time()
 * \see initialize()
 * \see normalize_velocity()
 * \see camera_initializer()
 * \see fill_photon_data_standard_camera()
 * \see fill_photon_data_camera_out_of_grid()
 */
extern "C" void ParticlesInit(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    VERBOSE_START("ParticlesInit")

    //get current time level
    const int tl = 0; //does not support time refinement

    //get grid array index
    const int gi_metric = CCTK_GroupIndex("ADMBaseX::metric");
    assert(gi_metric >= 0 && "Failed to get the metric group index");

    //passes camera information into arrays that can be used by the initialization funciton
    CCTK_INT int_params[5];
    CCTK_REAL real_params[40];
    setup_camera_initializer_reals(CCTK_PASS_CTOC, real_params, camera_out_of_grid, grid_bounds);
    setup_camera_initializer_ints(CCTK_PASS_CTOC, int_params, camera_out_of_bounds, camera_out_of_grid);
    real_params[38] = get_starting_time(CCTK_PASS_CTOC, grid_bounds);
    real_params[39] = *RX_t0;

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    { 
        const auto &patchdata = CarpetX::ghext->patchdata.at(patch);

        //ensures that no additional particle containers are initialized since this function gets called once per refinement level
        if (r_photons.size() < CarpetX::ghext->num_patches())
        {
            r_photons.push_back(std::make_unique<PC>(patchdata.amrcore.get()));
            
            auto &pc = r_photons.at(patch);
            
            //uses initialize method from BaseParticlesContainer which calls camera_initializer from RaytracingX
            pc->initialize(camera_initializer<ParticleData, PC>, real_params, int_params);
        }
    }

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch); //get particle data

        //loop over every refinement level in patch
        for (int lev = 0; lev < pd.leveldata.size(); ++lev)
        {
            //get grid arrays
            const auto &ld = pd.leveldata.at(lev);
            const auto &gd_metric = *ld.groupdata.at(gi_metric);
            const amrex::MultiFab &metric = *gd_metric.mfab[tl];
            
            pc->Redistribute();
            pc->normalize_velocity(metric, lev);
        }
    }

    CCTK_VINFO("Photon starting time is %f.", *RX_time + *RX_t0);

    VVERBOSE_END("ParticlesInit")
}

/**
 * \brief Write particle data to file
 * 
 * Uses BaseParticleContainer's \ref outputParticlesAscii(), itsef a wrapper of
 * AMReX \link https://github.com/AMReX-Codes/amrex/blob/1dfb2b721f048acea54ee4693fb534d69a0aaa29/Src/Particle/AMReX_ParticleContainer.H#L1035
 * WriteAsciiFile() \endlink to write particle data to a file every \ref particle_tsv_every iterations.
 * 
 * \see outputParticlesAscii()
 */
extern "C" void ParticlesPrint(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;

    VERBOSE_START("ParticlesPrint")

    const int it = cctkGH->cctk_iteration;

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        pc->outputParticlesAscii(it, particle_tsv_every, std::string(out_dir));
    }

    VVERBOSE_END("ParticlesPrint")
}

/**
 * \brief Check number of particles still in simulation
 * 
 * Calculates the total number of particles across all patches. Used as a diagnostic tool
 * and skips calculations if no photons remain.
 */
extern "C" void CheckParticleNumber(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;
    
    VERBOSE_START("CheckParticleNumber")

    long n_local = 0;

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch) {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        //for each level, get number of particles
        for (int lev = 0; lev < pd.leveldata.size(); ++lev) {
            n_local += pc->NumberOfParticlesAtLevel(lev, true, true);
        }
    }

    //add across all processors
    long n_global = n_local;
    amrex::ParallelDescriptor::ReduceLongSum(n_global);

    *num_photons = n_global;

    CCTK_VINFO("Found %ld particles remaining.", n_global);

    VVERBOSE_END("CheckParticleNumber")
}

/**
 * \brief Check number of particles still in simulation out of bounds
 * 
 * Calculates the total number of particles across all patches that are
 * out of the grid if \ref extended_camera.
 * 
 * \see num_particles_out_of_bounds()
 */
extern "C" void CheckOutOfBoundsParticlesNumber(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("CheckOutOfBoundsParticlesNumber")

    long n_local = 0;

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch) {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        //for each level, get number of particles out of bounds
        for (int lev = 0; lev < pd.leveldata.size(); ++lev) {
            n_local += pc->num_particles_out_of_bounds(lev, bounds);
        }
    }

    //add across all processors
    long n_global = n_local;
    amrex::ParallelDescriptor::ReduceLongSum(n_global);

    *num_photons_out_of_bounds = n_global;

    CCTK_VINFO("Found %ld particles remaining out of specified bounds.", *num_photons_out_of_bounds);

    VVERBOSE_END("CheckOutOfBoundsParticlesNumber")
}

/**
 * \brief Check if photon is in horizon or banned regions
 *
 * Checks if the photon is within the horizon check (see \ref check_horizon()) or a banned zone
 * (see \ref check_banned_zones()). Wrapper of \ref check_banned_zones() and check_horizon().
 * 
 * \see check_horizon()
 * \see check_banned_zones()
 */
extern "C" void CheckHorizonAndBannedRegions(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("CheckHorizonAndBannedRegions")

    if (*num_photons == 0) { return; }

    //get current time level
    const int tl = 0; //does not support time refinement

    //get grid array index
    const int gi_lapse = CCTK_GroupIndex("ADMBaseX::lapse");
    assert(gi_lapse >= 0 && "Failed to get the lapse group index");

    //get banned region information from parameters
    const CCTK_REAL regions_x[10] = {region_1_position[0], region_2_position[0], region_3_position[0], region_4_position[0], region_5_position[0], region_6_position[0], region_7_position[0], region_8_position[0], region_9_position[0], region_10_position[0]};
    const CCTK_REAL regions_y[10] = {region_1_position[1], region_2_position[1], region_3_position[1], region_4_position[1], region_5_position[1], region_6_position[1], region_7_position[1], region_8_position[1], region_9_position[1], region_10_position[1]};
    const CCTK_REAL regions_z[10] = {region_1_position[2], region_2_position[2], region_3_position[2], region_4_position[2], region_5_position[2], region_6_position[2], region_7_position[2], region_8_position[2], region_9_position[2], region_10_position[2]};
    const CCTK_REAL regions_radius[10] = {region_1_radius, region_2_radius, region_3_radius, region_4_radius, region_5_radius, region_6_radius, region_7_radius, region_8_radius, region_9_radius, region_10_radius};
    const CCTK_REAL regions_a[10] = {region_1_a, region_2_a, region_3_a, region_4_a, region_5_a, region_6_a, region_7_a, region_8_a, region_9_a, region_10_a};

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        //loop over every refinement level in patch
        for (int lev = 0; (lev < pd.leveldata.size()); ++lev)
        {
            //get grid arrays
            const auto &ld = pd.leveldata.at(lev);
            const auto &gd_lapse = *ld.groupdata.at(gi_lapse);
            const amrex::MultiFab &lapse = *gd_lapse.mfab[tl];
            
            pc->check_banned_zones(lev, banned_regions, regions_x, regions_y, regions_z, regions_radius, regions_a);
            pc->check_horizon(lapse, lev, max_energy);
        }
    }

    VVERBOSE_END("CheckHorizonAndBannedRegions")
}

/**
 * \brief Set the timestep for particle evolution
 * 
 * Chooses between the default time step from CarpetX and coarse_dt from \ref coarse_dtfac multiplied
 * by the delta space from the coarsest refinement level depending on if the particles are inside the grid
 * but outside the specified photon bounds.
 * 
 * \see extended_camera
 * \see CheckCamera()
 */
extern "C" void SetDeltaTime(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("SetDeltaTime")
    
    *RX_dt = (*num_photons_out_of_bounds > 0) ? coarse_dt : cctk_delta_time;

    VVERBOSE_END("SetDeltaTime")
}

/**
 * \brief Steps the the current particle time forward by the custom timestep
 * 
 * Steps forwards the particle time by the timestep from \ref SetDeltaTime().
 */
extern "C" void UpdateCustomTime(CCTK_ARGUMENTS) {
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("UpdateCustomTime")

    *RX_time += *RX_dt;

    CCTK_VINFO("Current particle time is now %f.", *RX_time + *RX_t0);

    VVERBOSE_END("UpdateCustomTime")
}

/**
 * \brief Redistribute particles according to current position
 * 
 * Moves particles to the particle container corresponding to the AMReX patch that contains the particles.
 * If particles are flagged for deletion, delete them. Wraps AMReX particle's \link https://amrex-codes.github.io/amrex/docs_html/Particle.html#redistribute redistribute \endlink
 * funciton.
 */
extern "C" void ParticlesRedistribute(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesRedistribute")

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        pc->Redistribute();
    }

    CCTK_Barrier(cctkGH);

    VVERBOSE_END("ParticlesRedistribute")
}

/**
 * \brief Evolve particle forward by one substep
 * 
 * Non-scheduled funciton that evolves each particle in current particle container by one RK4 substep
 * specified by the argument k. Used in \see ParticlesEvolveK1(), \see ParticlesEvolveK2(),
 * \see ParticlesEvolveK3(), \see ParticlesEvolveK4(). Wrapper of \ref evolve_kn().
 * 
 * @param k Which RK4 substep to do ($k=1,2,3,4$)
 * 
 * \see evolve_kn()
 * \see compute_rhs()
 */
void ParticlesEvolveKNHelper(CCTK_ARGUMENTS, const int k) {
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VVERBOSE_START("ParticlesEvolveKNHelper")

    if (*num_photons == 0) { return; }

    CCTK_Barrier(cctkGH);

    //get current time level
    const int tl = 0; //does not support time refinement

    //get grid array index
    const int gi_lapse = CCTK_GroupIndex("ADMBaseX::lapse");
    const int gi_shift = CCTK_GroupIndex("ADMBaseX::shift");
    const int gi_metric = CCTK_GroupIndex("ADMBaseX::metric");
    const int gi_curv = CCTK_GroupIndex("ADMBaseX::curv");
    const int gi_rho = CCTK_GroupIndex("HydroBaseX::rho");
    assert(gi_lapse >= 0 && "Failed to get the lapse group index");
    assert(gi_shift >= 0 && "Failed to get the shift group index");
    assert(gi_metric >= 0 && "Failed to get the metric group index");
    assert(gi_curv >= 0 && "Failed to get the curvature group index");
    assert(gi_rho >= 0 && "Failed to get the density group index");

    CCTK_Barrier(cctkGH);

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        //loop over every refinement level in patch
        for (int lev = 0; lev < pd.leveldata.size(); ++lev)
        {
            //get grid arrays
            const auto &ld = pd.leveldata.at(lev);
            const auto &gd_lapse = *ld.groupdata.at(gi_lapse);
            const auto &gd_shift = *ld.groupdata.at(gi_shift);
            const auto &gd_metric = *ld.groupdata.at(gi_metric);
            const auto &gd_curv = *ld.groupdata.at(gi_curv);
            const auto &gd_rho = *ld.groupdata.at(gi_rho);
            const amrex::MultiFab &lapse = *gd_lapse.mfab[tl];
            const amrex::MultiFab &shift = *gd_shift.mfab[tl];
            const amrex::MultiFab &metric = *gd_metric.mfab[tl];
            const amrex::MultiFab &curv = *gd_curv.mfab[tl];
            const amrex::MultiFab &rho = *gd_rho.mfab[tl];
            
            //evolve the particles forward by one substep
            pc->evolve_kn(k, cctk_iteration, lapse, shift, metric, curv, rho, lev, max_energy, *RX_dt, (*num_photons_out_of_bounds > 0) ? grid_bounds : bounds);
        }
    }

    VVERBOSE_END("ParticlesEvolveKNHelper")
}

/**
 * \brief Does the first substep of RK4
 *
 * Scheduled function that does the first substep of RK4 by calling \ref ParticlesEvolveKNHelper()
 * with $k=1$.
 * 
 * \see ParticlesEvolveKNHelper()
 */
extern "C" void ParticlesEvolveK1(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesEvolveK1")

    if (*num_photons == 0) { return; }

    ParticlesEvolveKNHelper(CCTK_PASS_CTOC, 1);

    VVERBOSE_END("ParticlesEvolveK1")
}

/**
 * \brief Does the second substep of RK4
 *
 * Scheduled function that does the first substep of RK4 by calling \ref ParticlesEvolveKNHelper()
 * with $k=2$.
 * 
 * \see ParticlesEvolveKNHelper()
 */
extern "C" void ParticlesEvolveK2(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesEvolveK2")

    if (*num_photons == 0) { return; }

    ParticlesEvolveKNHelper(CCTK_PASS_CTOC, 2);

    VVERBOSE_END("ParticlesEvolveK2")
}

/**
 * \brief Does the third substep of RK4
 *
 * Scheduled function that does the first substep of RK4 by calling \ref ParticlesEvolveKNHelper()
 * with $k=3$.
 * 
 * \see ParticlesEvolveKNHelper()
 */
extern "C" void ParticlesEvolveK3(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesEvolveK3")

    if (*num_photons == 0) { return; }

    ParticlesEvolveKNHelper(CCTK_PASS_CTOC, 3);

    VVERBOSE_END("ParticlesEvolveK3")
}

/**
 * \brief Does the fourth substep of RK4
 *
 * Scheduled function that does the first substep of RK4 by calling \ref ParticlesEvolveKNHelper()
 * with $k=4$.
 * 
 * \see ParticlesEvolveKNHelper()
 */
extern "C" void ParticlesEvolveK4(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesEvolveK4")

    if (*num_photons == 0) { return; }

    ParticlesEvolveKNHelper(CCTK_PASS_CTOC, 4);

    VVERBOSE_END("ParticlesEvolveK4")
}

/**
 * \brief Calculate conserved quantities associated with the Kerr metric
 * 
 * Calculates the conserved quantities $q_t$, $L_z$, and $V_iV^i$ in Kerr-Schild
 * coordinates for each particle and stores in the U0, U1, and U2 variables in 
 * the photon data structure. Wrapper of \ref calculate_kerr_conserved_quantities().
 * 
 * \see calculate_kerr_conserved_quantities()
 */
extern "C" void CalculateKerrConserved(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VVERBOSE_END("CalculateKerrConserved")

    if (*num_photons == 0) { return; }

    //get current time level
    const int tl = 0; //does not support time refinement

    //get grid array index
    const int gi_lapse = CCTK_GroupIndex("ADMBaseX::lapse");
    const int gi_shift = CCTK_GroupIndex("ADMBaseX::shift");
    const int gi_metric = CCTK_GroupIndex("ADMBaseX::metric");
    assert(gi_lapse >= 0 && "Failed to get the lapse group index");
    assert(gi_shift >= 0 && "Failed to get the shift group index");
    assert(gi_metric >= 0 && "Failed to get the metric group index");

    //for each patch on current processor
    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);

        //for each patch on current processor
        for (int lev = 0; lev < pd.leveldata.size(); ++lev)
        { 
            //get grid arrays
            const auto &ld = pd.leveldata.at(lev);
            const auto &gd_lapse = *ld.groupdata.at(gi_lapse);
            const auto &gd_shift = *ld.groupdata.at(gi_shift);
            const auto &gd_metric = *ld.groupdata.at(gi_metric);
            const amrex::MultiFab &lapse = *gd_lapse.mfab[tl];
            const amrex::MultiFab &shift = *gd_shift.mfab[tl];
            const amrex::MultiFab &metric = *gd_metric.mfab[tl];

            pc->calculate_kerr_conserved_quantities(lapse, shift, metric, lev);
        }
    }

    VVERBOSE_END("CalculateKerrConserved")
}

/**
 * \brief Outputs particle data upon deletion
 *
 * When particles are marked for deletion, output the final particle state to a file before the
 * particles are fully deleted by \ref ParticlesRedistribute(). Wrapper of write_deleted_particle_data().
 * 
 * \see write_deleted_particle_data()
 */
extern "C" void ParticlesPrintFinalData(CCTK_ARGUMENTS)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    VERBOSE_START("ParticlesPrintFinalData")

    for (int patch = 0; patch < CarpetX::ghext->num_patches(); ++patch)
    {
        auto &pc = r_photons.at(patch);
        auto &pd = CarpetX::ghext->patchdata.at(patch);
        for (int lev = 0; lev < pd.leveldata.size(); ++lev)
        { 
            pc->write_deleted_particle_data(lev, std::string(out_dir) + "/" + final_data_file_name);
        }
    }

    VVERBOSE_END("ParticlesPrintFinalData")
}

/**
 * \brief Deletes particle containers
 */
extern "C" int ParticlesContainerCleanUp(CCTK_ARGUMENTS)
{   
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    VERBOSE_START("ParticlesContainerCleanUp")

    amrex::Gpu::Device::synchronize();
    r_photons.clear();
    return 0;

    VVERBOSE_END("ParticlesContainerCleanUp")
}