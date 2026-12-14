/**
 * \page Parameters
 * 
 * The parameters for RaytracingX specified in \ref param.ccl are discussed here.
 * 
 * \section General Configuration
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
 * \subsubsection max_energy
 * \anchor max_energy
 * 
 * \b Type: Real
 * \b Default: 5M
 */