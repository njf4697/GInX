/**
 * \file RaytracingContainerMacros.hxx
 * 
 * \brief This file defines macros used in the RaytracingContainer class to define operations used multiple times
 * to limit stretches of identical code. For index macros, see \ref RaytracingX.h.
 */

#ifndef RAYTRACINGCONTAINERMACROS
#define RAYTRACINGCONTAINERMACROS

/**
 * \brief Calculates whether or not the particle is too close to the horizon.
 * 
 * Calculates whether or not the particle is too close to the horizon via
 * 
 * $\frac{\exp{\ln{\alpha p^t}}{\alpha}>{p^t}_{max}$
 * 
 * or equivalently
 * 
 * $\ln E>\ln(\alpha{p^t}_{max})$.
 * 
 * Used in \ref check_bounds() and \ref check_horizon().
 * 
 * \see max_energy
 */
#define HORIZON_BOUNDS_CHECK(alpha, lnE, max_E) (if lnE > log(max_e * alpha))

/**
 * \brief Calculates the reciprocal of the determinant of the spatial metric
 * 
 * Calculates $1/\det(\gamma)$ with 
 * $\det(\gamma)=
 * \gamma_{xx}\gamma_{yy}\gamma_{zz}
 * +2\gamma_{xy}\gamma_{xz}\gamma_{yz}
 * -\gamma_{xz}^2\gamma_{yy}
 * -\gamma_{yz}^2\gamma_{xx}
 * -\gamma_{xy}\gamma_{zz}$,
 * which is the standard matrix determinant written explicitly.
 * Uses $\gamma_{ij}$ stored in gamma[6] (see \ref Metric for information on how $\gamma_{ij}$ is stored). 
 * 
 * Example useage: const CCTK_REAL inv_det_gamma = INV_DET_GAMMA(gamma_x);
 * 
 * @param gamma Array containing $\gamma_ij$
 */
#define INV_DET_GAMMA(gamma) 1.0 / (gamma[G3_xx] * gamma[G3_yy] * gamma[G3_zz]   \
                               + 2. * gamma[G3_xy] * gamma[G3_xz] * gamma[G3_yz] \
                               - gamma[G3_xz] * gamma[G3_xz] * gamma[G3_yy]      \
                               - gamma[G3_yz] * gamma[G3_yz] * gamma[G3_xx]      \
                               - gamma[G3_xy] * gamma[G3_xy] * gamma[G3_zz])       

/**
 * \brief Calculates the inverse of the spatial metric
 * 
 * Calculates $\gamma^{ij}$ using $\gamma^{ik}\gamma_{jk}=\delta^i_j$. This uses inv_det_gamma calculated from \ref INV_DET_GAMMA. Written out,
 * $\gamma^{xx}=\frac{\gamma_{yy}\gamma_{zz}-\gamma_{yz}^2}{\det(\gamma)}$,
 * $\gamma^{xy}=\frac{\gamma_{yz}\gamma_{xz}-\gamma_{xy}\gamma_{zz}}{\det(\gamma)}$,
 * $\gamma^{xz}=\frac{\gamma_{xy}\gamma_{yz}-\gamma_{xz}\gamma_{yy}}{\det(\gamma)}$,
 * $\gamma^{yy}=\frac{\gamma_{xx}\gamma_{zz}-\gamma_{xz}^2}{\det(\gamma)}$,
 * $\gamma^{yz}=\frac{\gamma_{xz}\gamma_{xy}-\gamma_{xx}\gamma_{yz}}{\det(\gamma)}$,
 * $\gamma^{zz}=\frac{\gamma_{xx}\gamma_{yy}-\gamma_{xy}^2}{\det(\gamma)}$. 
 * Uses $\gamma_{ij}$ stored in gamma[6]
 * (see \ref Metric for information on how $\gamma_{ij}$ is stored).
 * 
 * Example usage: const amrex::GpuArray<CCTK_REAL, 6> gamma_inv_x = INV_GAMMA(gamma_x, inv_det_gamma);
 * 
 * @param gamma Array containing $\gamma_ij$
 * @param inv_det_gamma Scalar containing $1/\det(\gamma)$
 * 
 * \see INV_DET_GAMMA
 */
#define INV_GAMMA(gamma, inv_det_gamma) { (gamma[G3_yy] * gamma[G3_zz] - gamma[G3_yz] * gamma[G3_yz]) * inv_det_gamma, \
                                          (gamma[G3_yz] * gamma[G3_xz] - gamma[G3_xy] * gamma[G3_zz]) * inv_det_gamma, \
                                          (gamma[G3_xy] * gamma[G3_yz] - gamma[G3_xz] * gamma[G3_yy]) * inv_det_gamma, \
                                          (gamma[G3_xx] * gamma[G3_zz] - gamma[G3_xz] * gamma[G3_xz]) * inv_det_gamma, \
                                          (gamma[G3_xz] * gamma[G3_xy] - gamma[G3_xx] * gamma[G3_yz]) * inv_det_gamma, \
                                          (gamma[G3_xx] * gamma[G3_yy] - gamma[G3_xy] * gamma[G3_xy]) * inv_det_gamma}

/**
 * \brief Calculates the spatial inner product of a 3-vector
 * 
 * Calculates $v_iv^i$ with $v^i=v_j\gamma_{ij}$. Uses inv_gamma calculated from \ref INV_GAMMA. 
 * Uses $\gamma^{ij}$ stored in inv_gamma[6] (see \ref Metric for information on how $\gamma^{ij}$ is stored).
 * Expanded,
 * $v_iv^i=
 * v_x^2\gamma^{xx} +
 * v_y^2\gamma^{yy} +
 * v_z^2\gamma^{zz} +
 * 2v_xv_y\gamma^{xy} +
 * 2v_xv_z\gamma^{xz} +
 * 2v_yv_z\gamma^{yz}$.
 * 
 * Example usage: const CCTK_REAL V_sqr = SPATIAL_INNER_PRODUCT(V_down, gamma_inv_x);
 * 
 * @param V_down Array containing $v_i$
 * @param inv_gamma Array contianing $\gamma^{ij}
 * 
 * \see INV_GAMMA
 */
#define SPATIAL_INNER_PRODUCT(V_down, inv_gamma) V_down[0] * V_down[0] * inv_gamma[G3_xx] +       \
                                                 V_down[1] * V_down[1] * inv_gamma[G3_yy] +       \
                                                 V_down[2] * V_down[2] * inv_gamma[G3_zz] +       \
                                                 2.0 * V_down[0] * V_down[1] * inv_gamma[G3_xy] + \
                                                 2.0 * V_down[0] * V_down[2] * inv_gamma[G3_xz] + \
                                                 2.0 * V_down[1] * V_down[2] * inv_gamma[G3_yz]   
                                        
/**
 * \brief Raise the indices of a 3-vector with lowered indices
 * 
 * Calculates $v^i=v_j\gamma^{ij}. Uses inv_gamma calculated from \ref INV_GAMMA. 
 * Uses $\gamma^{ij}$ stored in inv_gamma[6] (see \ref Metric for information on how $\gamma^{ij}$ is stored).
 * 
 * Example usage: const amrex::GpuArray<CCTK_REAL, 3> V_up = RAISE_SPATIAL(V_down, gamma_inv_x);
 * 
 * @param V_down Array containing $v_i$
 * @param inv_gamma Array contianing $\gamma^{ij}
 * 
 * \see INV_GAMMA
 */
#define RAISE_SPATIAL(V_down, inv_gamma) {inv_gamma[G3_xx] * V_down[0] + inv_gamma[G3_xy] * V_down[1] + inv_gamma[G3_xz] * V_down[2], \
                                          inv_gamma[G3_xy] * V_down[0] + inv_gamma[G3_yy] * V_down[1] + inv_gamma[G3_yz] * V_down[2], \
                                          inv_gamma[G3_xz] * V_down[0] + inv_gamma[G3_yz] * V_down[1] + inv_gamma[G3_zz] * V_down[2]}

/**
 * \brief Skips deleted particles
 * 
 * For AMReX particles, if the ID is -1, the particle is marked for deletion. This macro detects if the particle is slated for deletion,
 * and if so, skips any subsequent calculations.
 */
#define SKIP_DELETED_PARTICLES if (particles[i].id() == -1) { return; }

#endif