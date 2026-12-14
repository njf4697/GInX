/**
 * \page parameters Parameters
 * 
 * The parameters for RaytracingX specified in \ref param.ccl are discussed here.
 * The categories are:
 * @li \ref gen_config_param "General Configuration"
 * @li \ref camera_param "Camera Parameters"
 * @li \ref image_param "Image Parameters"
 * @li \ref extended_camera "Extended Camera Parameters"
 * @li \ref banned_region_param "Banned Region Parameters"
 * @li \ref inheret_param "Inhereted Parameters"
 * 
 * \section gen_config_param General Configuration
 * 
 * The following parameters are used to configure RaytracingX.
 * 
 * \subsubsection do_raytracing
 * \anchor do_raytracing
 * 
 * \b Type: Boolean
 * \b Default: False
 * 
 * The parameter do_raytracing determines whether any RaytracingX routines are scheduled.
 * If do_raytracing is false, then nothing will be scheduled.
 * 
 * \subsubsection fast_light
 * \anchor fast_light
 * 
 * \b Type: Boolean
 * \b Default: True
 * 
 * 
 * This parameter determines whether the Fast Light (FL) approximation is used.
 * 
 * The 3+1 spacetime decomposition quantities are given as
 * $\alpha(t)$, $\beta^i(t)$, $\gamma_{ij}(t)$, and $K_{ij}(t)$ from the grid
 * variables where $t=t_0+\Delta t$. The FL approximation takes $\Delta_t\rightarrow0$,
 * such that the metric quantities are always evaluated at $t=t_0$. This includes
 * time derivatives, an important factor in $K_{ij}$. Thus, 
 * 
 * $K_{ij}(t_0)=-\frac{1}{2\alpha(t_0)}\left(\left.\partial_t\gamma_{ij}(t)\right\rvert_{t=t_0}-D_j\beta_i-D_i\beta_j\right)$
 * 
 * with $D_i\beta_j=\gamma_i^k\gamma_j^l\nabla_k\beta_l$.
 * 
 * Unless using some other code that sets the metric to the appropriate values (i.e. RaytracingXAST),
 * this parameter should be set to true since the particles are evolved backwards in time, and any numerical
 * data evolved backwards in time will not work correctly.
 * 
 * \subsubsection max_energy
 * \anchor max_energy
 * 
 * \b Type: Real
 * \b Default: 5M
 * 
 * The max_energy parameter defines how close to the horizon photons can get before they are deleted.
 * 
 * Photons moving into an event horizon will get more and more redshifted over time as they get closer
 * and closer to the horizon. The photons initialized by the camera have a given redshift set by $\ln E=\ln(\alpha p^t)$
 * with $p$ being the photon's four-momentum.
 * As these photons are evolved backwards in time, if they get closer and closer to the BH, then they would need to initially
 * have been more and more energetic at their starting points in order to redshift to the correct value, with
 * $p^t\rightarrow\infty$ as the photon gets closer and closer to the horizon. Thus, the photons are terminated if
 * 
 * $\frac{\exp{\ln{\alpha p^t}}{\alpha}>{p^t}_{max}$
 * 
 * or equivalently
 * 
 * $\ln E>\ln(\alpha{p^t}_{max})$
 * 
 * with ${p^t}_{max}$ corresponding to max_energy.
 * 
 * See \ref HORIZON_BOUNDS_CHECK, \ref check_horizon(), and \ref check_bounds() for implementation.
 * 
 * \subsubsection output_final_data
 * \anchor output_final_data
 * 
 * \b Type: Boolean
 * \b Default: True
 * 
 * The output_final_data parameter determines whether or not to output the data from the particles at the
 * moment they are deleted. If true, a file with the filename \ref final_data_file_name will be
 * in the output directory (see \ref final_data_output "Final Data Output"). Since this is the
 * data used to create the final images, the default is true.
 * 
 * \subsubsection final_data_file_name
 * \anchor final_data_file_name
 * 
 * \b Type: String
 * \b Default: "particle_data_on_deletion.tsv"
 * 
 * The final_data_file_name parameter gives the filename for the \ref final_data_output "Final Data Output"
 * output table, enabled by \ref output_final_data.
 * 
 * \subsubsection calculate_kerr_conserved_quantities
 * \anchor calculate_kerr_conserved_quantities
 * 
 * \b Type: Boolean
 * \b Default: False
 * 
 * The calculate_kerr_conserved_quantities parameter determines whether the U0, U1, and U2 columns in the
 * \ref output_every "Output Every Iteration" output table should be replaced with the quantities
 * $p_t$, $L_z$, and $V_iV^i$, which should all be conserved for Kerr spacetimes. The data is stored here because
 * the U0, U1, and U2 output is not used, and overwriting it here ensures that it is output by \ref output_every "Output Every Iteration"
 * which uses AMReX's \link https://github.com/AMReX-Codes/amrex/blob/1dfb2b721f048acea54ee4693fb534d69a0aaa29/Src/Particle/AMReX_ParticleContainer.H#L1035 WriteAsciiFile() \endlink.
 * 
 * \subsubsection verbose
 * \anchor verbose
 * 
 * \b Type: Boolean
 * \b Default: False
 * 
 * The verbose parameter, if set to true, prints output when any scheduled functions begins.
 * 
 * \subsubsection very_verbose
 * \anchor very_verbose
 * 
 * \b Type: Boolean
 * \b Default: False
 * 
 * The very_verbose parameter, if set to true, prints output when any scheduled functions begins and ends, as well
 * as additional functions.
 * 
 * \section camera_param Camera Parameters
 */