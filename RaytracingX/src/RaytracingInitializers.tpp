/**
 * \file RaytracingInitializers.tpp
 * \brief Contains the code necessary to initialize photons via a camera
 *
 * This file contains the necessary code to initialize the photons via the camera specified by user via the given parameters. The particles that are created
 * do so based on the fields in the \ref RaytracingPhotonsData struct.
 * 
 * \see RaytracingContainer.hxx
 * \see RaytracingEvolution.hxx
 */
#include "RaytracingContainer.hxx"
#include "RaytracingContainerMacros.hxx"
#include "AMReX_GpuDevice.H"

/**
 * \brief Conversion factor from degrees to radians (180/$pi$)
 */
#define DEG2RAD 0.01745329251

/**
 * \brief Gives readable names to the values passed to the camera initializer funciton
 * 
 * These macro definitions are only to make it more clear what each part of real_params (see \ref setup_camera_initializer_reals)
 * and int_params (see \ref setup_camera_initializer_ints) actually are.
 * 
 * e0, e1, e2, and e3 are the orthonormal basis vectors defined by the camera parameters. 
 * e0 is parallel to the camera's worldline, usually (1, 0, 0, 0).
 * e1 is parallel to the camera's facing direction.
 * e2 is parallel to the direction that defines 'up' in the camera's reference frame.
 * e3 is parallel to the 'right' direction in the camera's reference frame.
 * 
 * alpha_h is the horizontal field of view of the camera in radians.
 * alpha_v is the verical field of view of the camera in radians.
 * lapse is the lapse from the 3+1 spacetime decomposition interpolated at the camera's position.
 * num_pixels_width and num_pixels_height are the number of pixels of the image horizontally and vertically respectfully.
 * camera_pos are the x, y, and z coordinates of the camera.
 */
#define DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS const CCTK_REAL bounds[6] = {real_params[32], real_params[33], real_params[34], real_params[35], real_params[36], real_params[37]}; \
                                                         const CCTK_REAL e0[4] = {real_params[10], real_params[11], real_params[12], real_params[13]};                                       \
                                                         const CCTK_REAL e1[4] = {real_params[14], real_params[15], real_params[16], real_params[17]};                                       \
                                                         const CCTK_REAL e2[4] = {real_params[18], real_params[19], real_params[20], real_params[21]};                                       \
                                                         const CCTK_REAL e3[4] = {real_params[22], real_params[23], real_params[24], real_params[25]};                                       \
                                                         const CCTK_REAL alpha_h = real_params[26];                                                                                          \
                                                         const CCTK_REAL alpha_v = real_params[27];                                                                                          \
                                                         const CCTK_REAL lapse = real_params[28];                                                                                            \
                                                         const CCTK_REAL shift_lower[3] = {real_params[1], real_params[2], real_params[3]};                                                  \
                                                         const CCTK_INT num_pixels_width = int_params[0];                                                                                    \
                                                         const CCTK_INT num_pixels_height = int_params[1];                                                                                   \
                                                         const CCTK_REAL camera_pos[3] = {real_params[29], real_params[30], real_params[31]};                                                \
                                                         const bool camera_out_of_bounds = int_params[3] > 1;                                                                                \
                                                         const bool camera_out_of_grid = int_params[3] > 0;                                                                                  \
                                                         const CCTK_INT num_pixels = num_pixels_width * num_pixels_height;                                                                   \
                                                         const bool calculate_kerr_conserved_quantities = (int_params[2] == 1);                                                              \
                                                         const bool fast_light = (int_params[4] == 1);                                                                                       \
                                                         const CCTK_REAL starting_time = real_params[38];                                                                                    \
                                                         const CCTK_REAL other_initial_time = real_params[39];                                                                  

template <typename StructType, typename ParticleTile>
void fill_photon_data_standard_camera(
    ParticleTile& particle_tile,
    const CCTK_INT local_particle_id,
    const CCTK_INT next_id,
    const CCTK_INT* int_params,
    const CCTK_REAL* real_params,
    const int local_offset)
{
    DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS

    auto arrdata = particle_tile.GetStructOfArrays().realarray();
    auto ptd = particle_tile.getParticleTileData();
      
    //get the 1D image-space index for the current pixel, defined by offsets
    //of pixels already generalted
    int pidx = local_offset + local_particle_id;

    //convert 1D index to 2D
    int i = pidx % num_pixels_width;
    int j = pidx / num_pixels_width;

    //horizontal and vertical offsets from the current pixel to the image center
    CCTK_REAL a_adj = ((2.0 * (i + 0.5)) / num_pixels_width - 1.0) * tan(alpha_h / 2.0);  // a_{adj} = (2a-1)tan(\alpha_h/2)
    CCTK_REAL b_adj = ((2.0 * (j + 0.5)) / num_pixels_height - 1.0) * tan(alpha_v / 2.0); // b_{adj} = (2b-1)tan(\alpha_v/2)

    //normalization constant
    CCTK_REAL C = sqrt(1 + pow(b_adj, 2) + pow(a_adj, 2));

    //4-vector parallel to geodesic, positioned at camera, facing AWAY from corresponding pixel
    //because photons are evolved backwards through time, e2 index inverted so
    //i,j=0 is upper-left corner of image
    CCTK_REAL chi[4];
    chi[0] = C * e0[0] - e1[0] + b_adj * e2[0] - a_adj * e3[0];
    chi[1] = C * e0[1] - e1[1] + b_adj * e2[1] - a_adj * e3[1];
    chi[2] = C * e0[2] - e1[2] + b_adj * e2[2] - a_adj * e3[2];
    chi[3] = C * e0[3] - e1[3] + b_adj * e2[3] - a_adj * e3[3];

    //lower index
    CCTK_REAL chi_lower[4];
    vectorToOneFormArr(chi_lower, chi, real_params);

    //set new particle information
    ptd.id(local_particle_id) = next_id; //next valid AMReX particle ID
    ptd.cpu(local_particle_id) = amrex::ParallelDescriptor::MyProc();

    //set initial particle position
    ptd.pos(0, local_particle_id) = camera_pos[0];
    ptd.pos(1, local_particle_id) = camera_pos[1];
    ptd.pos(2, local_particle_id) = camera_pos[2];

    //set initial particle velocity
    CCTK_REAL A = 1 / (lapse * chi[0]);
    arrdata[StructType::vx][local_particle_id] = chi_lower[1] * A; 
    arrdata[StructType::vy][local_particle_id] = chi_lower[2] * A;
    arrdata[StructType::vz][local_particle_id] = chi_lower[3] * A;

    //initialize other particle values
    arrdata[StructType::ln_E][local_particle_id] = 0; //arbitrary choice for initial E=1, can be scaled
    arrdata[StructType::tau][local_particle_id] = 0; //optical depth (currently unused)
    arrdata[StructType::time][local_particle_id] = (!fast_light) ? -starting_time + other_initial_time : 0.0; //depends on if fast_light is being used

    //The pixel indices *should* be ints, but the BaseParticlesContainer class does not easily extend with integer parameters, so it is stored as a real instead.
    //While this is hacky, it is done for clarity and ease of output. It is possible to add an integer variable at runtime, but this wouldn't be written to disk
    //in the standard AMReX particle output routine.
    arrdata[StructType::pixel_number][local_particle_id] = (CCTK_REAL) pidx;
    //should also be int, see above
    arrdata[StructType::deletion_reason][local_particle_id] = 0.0;

    //initialize all UN and kn fields of photon data structure to zero
    for (int i = StructType::U0; i < StructType::n_attributes; i++)
    {
        arrdata[i][local_particle_id] = 0.0;
    }

    //store in yet-to-be-used U0, U1, U2
    if (calculate_kerr_conserved_quantities)
    {
        //get \beta^i, since it's not passed in (technically inefficient since \beta^i was already calculated
        //and doing it for every particle is slow, but it's quick enough, not usually done since this normally
        //doesn't run, and improves readability)
        CCTK_REAL inv_gamma[6];
        invertSpatialMetricArr(inv_gamma, real_params);

        CCTK_REAL shift_raised[3] = RAISE_SPATIAL(shift_lower, inv_gamma);

        const CCTK_REAL V_down[3] = {arrdata[StructType::vx][local_particle_id], arrdata[StructType::vy][local_particle_id], arrdata[StructType::vz][local_particle_id]};
        
        //q^t=E(\alpha-\beta^iv_i)
        arrdata[StructType::U0][local_particle_id] = (lapse - (shift_raised[0]*V_down[0] + shift_raised[1]*V_down[1] + shift_raised[2]*V_down[2]));
        //L_z=E(xv_y-yv_x)
        arrdata[StructType::U1][local_particle_id] = (camera_pos[0]*V_down[1] - camera_pos[1]*V_down[0]);
        //v_iv^i=1
        arrdata[StructType::U2][local_particle_id] = SPATIAL_INNER_PRODUCT(V_down, inv_gamma);
    }
}

template <typename StructType, typename ParticleTile>
void fill_photon_data_camera_out_of_grid(
    ParticleTile& particle_tile,
    const CCTK_INT local_particle_id,
    const CCTK_INT next_id,
    const CCTK_INT* int_params,
    const CCTK_REAL* real_params,
    const int local_offset)
{
    DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS

    auto arrdata = particle_tile.GetStructOfArrays().realarray();
    auto ptd = particle_tile.getParticleTileData();
      
    //get the 1D image-space index for the current pixel, defined by offsets
    //of pixels already generalted
    int pidx = local_offset + local_particle_id;

    //convert 1D index to 2D
    int i = pidx % num_pixels_width;
    int j = pidx / num_pixels_width;

    //horizontal and vertical offsets from the current pixel to the image center
    CCTK_REAL a_adj = ((2.0 * (i + 0.5)) / num_pixels_width - 1.0) * tan(alpha_h / 2.0);  // a_{adj} = (2a-1)tan(\alpha_h/2)
    CCTK_REAL b_adj = ((2.0 * (j + 0.5)) / num_pixels_height - 1.0) * tan(alpha_v / 2.0); // b_{adj} = (2b-1)tan(\alpha_v/2)

    //get unit vector in direction of ray (in flat spacetime), note that it is NOT reversed
    CCTK_REAL ray_dir[3];
    for (int d = 0; d < 3; d++)
    {
      ray_dir[d] =  e1[d+1] - b_adj*e2[d+1] + a_adj*e3[d+1];
    }
    CCTK_REAL ray_inv_mag = 1.0 / sqrt(ray_dir[0]*ray_dir[0] + ray_dir[1]*ray_dir[1] + ray_dir[2]*ray_dir[2]);
    for (int d = 0; d < 3; d++)
    {
      ray_dir[d] *= ray_inv_mag;
    }

    //set the initial photon position to be the camera position plus v\Delta t with \Delta t coming from get_starting_time()
    const CCTK_REAL pos[3] = {camera_pos[0] + starting_time*ray_dir[0], camera_pos[1] + starting_time*ray_dir[1], camera_pos[2] + starting_time*ray_dir[2]};

    //set new particle information
    ptd.id(local_particle_id) = next_id; //next valid AMReX particle ID
    ptd.cpu(local_particle_id) = amrex::ParallelDescriptor::MyProc();

    //set initial particle position
    ptd.pos(0, local_particle_id) = pos[0];
    ptd.pos(1, local_particle_id) = pos[1];
    ptd.pos(2, local_particle_id) = pos[2];
    
    //set initial particle velocity (now reversed for backwards-in-time evolution)
    arrdata[StructType::vx][local_particle_id] = -ray_dir[0]; 
    arrdata[StructType::vy][local_particle_id] = -ray_dir[1];
    arrdata[StructType::vz][local_particle_id] = -ray_dir[2];

    //initialize other particle values
    arrdata[StructType::ln_E][local_particle_id] = 0; //arbitrary choice for initial E=1, can be scaled
    arrdata[StructType::tau][local_particle_id] = 0; //optical depth (currently unused)
    arrdata[StructType::time][local_particle_id] = (!fast_light) ? -starting_time + other_initial_time : 0.0; //depends on if fast_light is being used (initial time for photons to move is added)

    //The pixel indices *should* be ints, but the BaseParticlesContainer class does not easily extend with integer parameters, so it is stored as a real instead.
    //While this is hacky, it is done for clarity and ease of output. It is possible to add an integer variable at runtime, but this wouldn't be written to disk
    //in the standard AMReX particle output routine.  arrdata[StructType::pixel_number][local_particle_id] = (CCTK_REAL) pidx;
    arrdata[StructType::pixel_number][local_particle_id] = (CCTK_REAL) pidx;
    //should also be int, see above
    arrdata[StructType::deletion_reason][local_particle_id] = 0.0;

    //initialize all UN and kn fields of photon data structure to zero
    for (int i = StructType::U0; i < StructType::n_attributes; i++)
    {
        arrdata[i][local_particle_id] = 0.0;
    }
}

template <typename StructType, typename ParticleContainerClass>
void camera_initializer(
    ParticleContainerClass &pc,
    const CCTK_REAL *real_params,
    const CCTK_INT *int_params)
{
    CCTK_INFO("Initializing particles using the RaytracingX::camera_initializer");

    DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS

    const CCTK_INT level = 0;
  
    //Assert that the number of pixels is valid. This is due to a hack storing the pixel id as a real, and 16,777,217 is the first integer to not be exact in IEEE 32-bit floats. Reasoning for hack explained below.
    if (num_pixels > 16777216) {
      CCTK_ERROR("Number of pixels exceeds the maximum of 16,777,216.");
    }

    //get the number of tiles the current processor has
    int local_tiles = 0;
    for (amrex::MFIter mfi = pc.MakeMFIter(level); mfi.isValid(); ++mfi)
    {
      local_tiles++;
    }

    //get total number of tiles across all processors
    int total_tiles = local_tiles;
    MPI_Allreduce(MPI_IN_PLACE, &total_tiles, 1, MPI_INT, MPI_SUM, amrex::ParallelDescriptor::Communicator());

    //get the total number of tiles from all processors with a processor number less than the current
    int current_tile = 0;
    MPI_Exscan(&local_tiles, &current_tile, 1, MPI_INT, MPI_SUM, amrex::ParallelDescriptor::Communicator());
    if (amrex::ParallelDescriptor::MyProc() == 0)
    {
        current_tile = 0; //ensure that the value for the 0th processor is valid
    }

    //iterating over all the tiles for this processor
    for (amrex::MFIter mfi = pc.MakeMFIter(level); mfi.isValid(); ++mfi)
    { 
        //get the corresponding number of particles for this tile.
        const unsigned int particles_per_tile = num_pixels / total_tiles + (current_tile < num_pixels % total_tiles); // num_pixels/total_tiles but if there's a remainder R, then add 1 to the first R tiles
        //get the total number of particles for all tiles with a lower index
        const int local_offset = current_tile * (num_pixels / total_tiles) + std::min(current_tile, num_pixels % total_tiles); // current_tile*(num_pixels/total_tiles) but if there's a remainder R, then add current_tile if current_tile<=R, else add R

        //get appropriate pointers to PC data fields
        auto &particle_tile = pc.DefineAndReturnParticleTile(level, mfi);
        assert(particle_tile.numParticles() == 0); //make sure particle container is empty
        particle_tile.resize(particles_per_tile); //increase memory allocated to particle container.
        auto arrdata = particle_tile.GetStructOfArrays().realarray();
        auto ptd = particle_tile.getParticleTileData();

        #pragma omp parallel for //for each particle on the current tile
        for (int local_particle_id = 0; local_particle_id < particles_per_tile; ++local_particle_id)
        { 
            //get the AMReX ID for the next particle
            const CCTK_INT next_id = ParticleContainerClass::ParticleType::NextID();

            //choose which initializer to use
            if (camera_out_of_grid)
            {
                fill_photon_data_camera_out_of_grid<StructType>(particle_tile, local_particle_id, next_id, int_params, real_params, local_offset);
            }
            else //default
            {
                fill_photon_data_standard_camera<StructType>(particle_tile, local_particle_id, next_id, int_params, real_params, local_offset);
            }
        }

        current_tile++;
    }

    pc.Redistribute();
    pc.SortParticlesByCell();
    CCTK_VINFO("%ld particles created", pc.TotalNumberOfParticles());
}

void setup_camera_initializer_reals(
    CCTK_ARGUMENTS,
    CCTK_REAL* real_params,
    const bool camera_out_of_grid,
    const PhotonBounds bounds)
{
    DECLARE_CCTK_ARGUMENTS
    DECLARE_CCTK_PARAMETERS

    //get metric at camera posiiton
    Metric metric;
    if (camera_out_of_grid) //if camera out of grid, use flat metric and skip ahead time until all photons are in bounds assuming flat metric
    {
        if (!extended_camera) //camera should never be out of grid if !extended_camera
        {
            CCTK_VERROR("Camera must be between (%f, %f, %f) and (%f, %f, %f).", UNPACK6V(bounds.get()));
        }
        fillMetricFlat(CCTK_PASS_CTOC, &metric);
    }
    else //default, get metri at camera position
    {
        interpolateMetricAtPoint(CCTK_PASS_CTOC, &metric, camera_pos[0], camera_pos[1], camera_pos[2]); //interpolate metric values and store in Metric struct
    }

    //create orthonormal basis for camera POV
    CCTK_REAL e0[4];
    CCTK_REAL e1[4];
    CCTK_REAL e2[4];
    CCTK_REAL e3[4];
    gramSchmidtProcess(CCTK_PASS_CTOC, e0, e1, e2, e3, &metric); 

    //convert FOV to radians
    CCTK_REAL alpha_h = DEG2RAD * horizontal_fov;
    CCTK_REAL alpha_v = DEG2RAD * vertical_fov;

    real_params[0] = metric.g_tt();
    real_params[1] = metric.beta_lx;
    real_params[2] = metric.beta_ly;
    real_params[3] = metric.beta_lz;
    real_params[4] = metric.gamma_xx;
    real_params[5] = metric.gamma_xy;
    real_params[6] = metric.gamma_xz;
    real_params[7] = metric.gamma_yy;
    real_params[8] = metric.gamma_yz;
    real_params[9] = metric.gamma_zz;
    real_params[10] = e0[0];
    real_params[11] = e0[1];
    real_params[12] = e0[2];
    real_params[13] = e0[3];
    real_params[14] = e1[0];
    real_params[15] = e1[1];
    real_params[16] = e1[2];
    real_params[17] = e1[3];
    real_params[18] = e2[0];
    real_params[19] = e2[1];
    real_params[20] = e2[2];
    real_params[21] = e2[3];
    real_params[22] = e3[0];
    real_params[23] = e3[1];
    real_params[24] = e3[2];
    real_params[25] = e3[3];
    real_params[26] = alpha_h;
    real_params[27] = alpha_v;
    real_params[28] = metric.alpha;
    real_params[29] = camera_pos[0];
    real_params[30] = camera_pos[1];
    real_params[31] = camera_pos[2];
    real_params[32] = bounds.get_xmin();
    real_params[33] = bounds.get_xmax();
    real_params[34] = bounds.get_ymin();
    real_params[35] = bounds.get_ymax();
    real_params[36] = bounds.get_zmin();
    real_params[37] = bounds.get_zmax();
  }

void setup_camera_initializer_ints(
    CCTK_ARGUMENTS,
    CCTK_INT* int_params,
    const bool camera_out_of_bounds,
    const bool camera_out_of_grid)
{
    DECLARE_CCTK_ARGUMENTS
    DECLARE_CCTK_PARAMETERS

    int_params[0] = num_pixels_width;
    int_params[1] = num_pixels_height;
    int_params[2] = calculate_kerr_conserved_quantities ? 1 : 0;
    int_params[3] = camera_out_of_grid ? (camera_out_of_bounds ? 2 : 1) : 0; 
    int_params[4] = fast_light ? 1 : 0;
}

CCTK_REAL get_starting_time(
    CCTK_ARGUMENTS,
    PhotonBounds bounds)
{
    DECLARE_CCTK_PARAMETERS;
    DECLARE_CCTK_ARGUMENTS;

    //assume flat metric
    Metric metric;
    fillMetricFlat(CCTK_PASS_CTOC, &metric);

    //create orthonormal basis for camera POV
    CCTK_REAL e0[4];
    CCTK_REAL e1[4];
    CCTK_REAL e2[4];
    CCTK_REAL e3[4];
    gramSchmidtProcess(CCTK_PASS_CTOC, e0, e1, e2, e3, &metric); 

    //convert FOV to radians
    CCTK_REAL alpha_h = DEG2RAD * horizontal_fov;
    CCTK_REAL alpha_v = DEG2RAD * vertical_fov;

    //get maximum time until all photons are inside bounds
    CCTK_REAL max_t = 0;
    for (int i = -1; i < 2; i += 2) {
        for (int j = -1; j < 2; j += 2) { //for each corner of the image
            CCTK_REAL t_enter;
            CCTK_REAL t_exit;
            CCTK_REAL ray_dir[3];
            
            //get unit vector in direction of camera
            for (int d = 0; d < 3; d++)
            {
                ray_dir[d] =  e1[d+1] - j*tan(alpha_v / 2.0)*e2[d+1] + i*tan(alpha_h / 2.0)*e3[d+1];
            }
            CCTK_REAL ray_inv_mag = 1.0 / sqrt(ray_dir[0]*ray_dir[0] + ray_dir[1]*ray_dir[1] + ray_dir[2]*ray_dir[2]);
            for (int d = 0; d < 3; d++)
            {
                ray_dir[d] *= ray_inv_mag;
            }
            
            //check to see if ray collides with bounds, and if so, values of t_enter and t_exit are modified
            if (!rayBoxIntersection(camera_pos, ray_dir, bounds.get(), t_enter, t_exit))
            {
                CCTK_ERROR("Out-of-bound camera's view frustrum doesn't completely intersect with the bounds. Check camera settings.");
            }
          
            max_t = MAX(max_t, t_enter);
        }   
    }
    return max_t;
}   

CCTK_REAL check_camera_direction(
    CCTK_ARGUMENTS,
    PhotonBounds bounds)
{
    return get_starting_time(CCTK_PASS_CTOC, bounds);
}