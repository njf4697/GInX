/**
 * \file RaytracingInitializers.cxx
 * \brief Contains the code necessary to initialize photons via a camera
 *
 * This file contains the necessary, non-templated code to initialize the photons via the camera specified by user via the given parameters. The particles that are created
 * do so based on the fields in the \ref RaytracingPhotonsData struct.
 * 
 * \see RaytracingContainer.hxx
 * \see RaytracingEvolution.hxx
 * \see RaytracingInitializers.tpp
 */

#include "RaytracingContainer.hxx"
#include "RaytracingContainerMacros.hxx"
#include "AMReX_GpuDevice.H"

void setup_camera_initializer_reals(
    CCTK_ARGUMENTS,
    CCTK_REAL* real_params,
    const bool camera_out_of_grid,
    const PhotonBounds bounds)
{
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    VVERBOSE_START("setup_camera_initializer_reals")

    //get metric at camera posiiton
    Metric metric;
    if (camera_out_of_grid) //if camera out of grid, use flat metric and skip ahead time until all photons are in bounds assuming flat metric
    {
        if (!extended_camera) //camera should never be out of grid if !extended_camera
        {
            CCTK_VERROR("Camera must be between (%f, %f, %f) and (%f, %f, %f).", bounds.get_xmin(), bounds.get_ymin(), bounds.get_zmin(), bounds.get_xmax(), bounds.get_ymax(), bounds.get_zmax());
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

    VVERBOSE_END("setup_camera_initializer_reals")
  }

void setup_camera_initializer_ints(
    CCTK_ARGUMENTS,
    CCTK_INT* int_params,
    const bool camera_out_of_bounds,
    const bool camera_out_of_grid)
{
    DECLARE_CCTK_ARGUMENTS
    DECLARE_CCTK_PARAMETERS

    VVERBOSE_START("setup_camera_initializer_ints")

    int_params[0] = num_pixels_width;
    int_params[1] = num_pixels_height;
    int_params[2] = calculate_kerr_conserved_quantities ? 1 : 0;
    int_params[3] = camera_out_of_grid ? (camera_out_of_bounds ? 2 : 1) : 0; 
    int_params[4] = fast_light ? 1 : 0;

    VVERBOSE_END("setup_camera_initializer_ints")
}

CCTK_REAL get_starting_time(
    CCTK_ARGUMENTS,
    PhotonBounds bounds)
{
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;

    VVERBOSE_START("get_starting_time")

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

    VVERBOSE_END("get_starting_time")
}   

CCTK_REAL check_camera_direction(
    CCTK_ARGUMENTS,
    PhotonBounds bounds)
{
    DECLARE_CCTK_ARGUMENTS;
    DECLARE_CCTK_PARAMETERS;
    
    VVERBOSE_START("check_camera_direction")

    return get_starting_time(CCTK_PASS_CTOC, bounds);

    VVERBOSE_END("check_camera_direction")
}