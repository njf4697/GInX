/**
 * \file RaytracingContainer.hxx
 * 
 * \brief Defines the \ref RaytracingX::RaytracingParticlesContainer class
 * 
 * Extends from \ref GInX::BaseParticleContainer class, which itself is based on
 * \link https://amrex-codes.github.io/amrex/docs_html/Particle.html AMReX particles \endlink.
 * Also contains declarations for \ref RaytracingInitializers.cxx
 * 
 * \see BaseParticleContainer
 * \see ParticleContainer
 * \see RaytracingContainerUtils.tpp
 * \see RaytracingContainerManagers.tpp
 * \see RaytracingContainerRK4.tpp
 */

#ifndef RAYTRACINGCONTAINER
#define RAYTRACINGCONTAINER

//RaytracingX thorn
#include "RaytracingX.h"  
#include "RaytracingContainerMacros.hxx"
//BaseParticlesContainer thorn
#include "BaseParticlesContainer.hxx"
//ParticlesContainer thorn
#include "Photons.hxx"
#include "ParticlesContainer.hxx"
//ParticlesSolverUtilities thorn
#include "Interpolator.hxx"

#include <AMReX_ParallelDescriptor.H>
#include <fstream>
#include <AMReX_Particles.H>
#include <AMReX_AmrParticles.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_MFIter.H>

namespace RaytracingX
{

template <typename StructType>
class RaytracingParticlesContainer : public GInX::BaseParticleContainer<RaytracingParticlesContainer<StructType>, StructType>
{

/**
 * \brief RaytracingParticlesContainer class definition.
 *
 * The following class declares the needed functions to evolve the position and
 * velocity of the photons in the simulation for raytracing purposes. \ref compute_rhs(), \ref evolve_kn(),
 * \ref check_banned_zones(), and \ref normalize_velocity() are based on, and thus similar to those found 
 * in \ref BaseParticleContainer and/or \ref ParticleContainer. The particles in the container have parameters
 * given in \ref RaytracingPhotonsData.
 * 
 * \see evolve_kn()
 * \see compute_rhs()
 * \see check_horizons()
 */

protected:
    CCTK_REAL mass = 0.;

public:
    using Base =
        GInX::BaseParticleContainer<RaytracingParticlesContainer<StructType>,StructType>;
    using Base::Base;

    /**
     * \brief Constructor
     * 
     * Uses constructer from \ref BaseParticleContainer, but the template StructType
     * substitution ensures the appropriate amount of memory is allocated when the substitution 
     * \ref RaytracingPhotonsData-->StructType is made.
     */
    RaytracingParticlesContainer(amrex::AmrCore *amr_core, const CCTK_REAL m)
        : Base(amr_core), mass{m} { };

    ~RaytracingParticlesContainer() = default;

    /**
     * \brief Gets the index of the interpolation stencil center point
     * 
     * Gets the index of the interpolation stencil center point (see Interpolator.hxx) for
     * grid function interpolation for the appropriate dimension. This is done for each
     * dimension separately. Note that this function does not check that the returned index is valid
     * (see \ref interp_index_is_in_bounds()).
     * 
     * @param point The real-value position of the requested interpolation point in the relevant dimention
     * @param lower The real-value lower bound
     * @param upper The real-value upper bound
     * @param dx The spatial step size
     * 
     * \return The index into the grid arrays of the grid function in the relevant dimention
     * 
     * \see interp_index_is_in_bounds()
     * \see compute_rhs()
     * \see interpolate_array()
     * \see d_interpolate_array()
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
    static int get_interpolation_center(
        const CCTK_REAL point,
        const CCTK_REAL lower,
        const CCTK_REAL upper,
        const CCTK_REAL dx);
    
    /** \brief Checks to make sure that the index for interpolation is in bounds of the simulation
     * 
     * The interpolation index for each dimension i0, j0, k0 is checked to make sure that it lies within the grid.
     * If it is outside the grid bounds, the particle is flagged for deletion and marked as unstable (see \ref compute_rhs()). This is
     * a fallback routine to ensure no out of bounds reads are done for the grid arrays.
     * 
     * @param i0 Interpolation index into grid array for point in $x$ direction
     * @param j0 Interpolation index into grid array for point in $y$ direction
     * @param k0 Interpolation index into grid array for point in $z$ direction
     * @param lower Vector containing the lower bounds for valid indices into the grid array
     * @param upper Vector containing the upper bounds for valid indices into the grid array
     * 
     * \return Boolean, true if interpolation index is outside grid, false otherwise
     * 
     * \see compute_rhs()
     * \see interpolate_array()
     * \see d_interpolate_array()
     * \see interpolate_array()
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
    static bool interp_index_is_in_bounds(
        const long i0,
        const long j0,
        const long k0,
        const amrex::GpuArray<int, 3> lower,
        const amrex::GpuArray<int, 3> upper);
    
    /**
     * \brief Finds the number of particles that are inside the grid but outside the specified bounds (if applicable)
     * 
     * When \ref extended_camera is true, particles are evolved using a coarser timesteps (see \ref coarse_dtfac) if until they are all
     * inside the specified bounds set by \ref use_custom_bounds. The number of particles outside the specifed bounds is used 
     * to find when to change the time step.
     * 
     * @param lev Refinement level of current particle container
     * @param bounds A \ref PhotonBounds struct containing the custom bounds set by \ref use_custom_bounds
     * 
     * \return The number of particles that are inside the grid but outside the specified bounds
     * 
     * \see use_custom_bounds
     * \see SetDeltaTime()
     * \see CheckOutOfBoundsParticlesNumber()
     */
    long num_particles_out_of_bounds(
        const int &lev,
        const PhotonBounds &bounds);
    
    /**
     * \brief Writes data from all processors to one file
     * 
     * Data can be passed from all processors to be written in a single file for output. Used in 
     * \ref write_deleted_particle_data(). Order is not guaranteed.
     * 
     * @param filename File to write to
     * @param data String to write to file
     * 
     * \see write_deleted_particle_data()
     */
    static void write_to_one_file(
        std::string filename,
        std::string data);
    
    /**
     * \brief Write particle data to file upon particle deletion
     * 
     * A wrapper around \ref write_to_one_file() that outputs the state of the particle upon deletion. This
     * data is used to create the images.
     * 
     * @param lev Refinement level of current particle container
     * @param final_data_file_name Output filename for final particle data given by \ref final_data_file_name.
     * 
     * \see write_to_one_file()
     * \see final_data_file_name
     * \see ParticlesPrintFinalData()
     */
    void write_deleted_particle_data(
        const int &lev,
        std::string final_data_file_name);
    
    /**
     * \brief Compute right-hand side for evolution equation
     * 
     * Computes the right-hand side of the evolution equation ($k_1$ through $k_4$) for 4th-order Runge-Kutta evolution.
     * Called by \ref evolve_kn() for each $k_n$ in RK4. This method is called four times for each particle
     * in every particle container per iteration.
     * 
     * The evolution equations for geodesic evolution in 3+1 spacetime decomposition are
     * 
     * \f{eqnarray*}{
     * \frac{d}{dt} U[i] = \alpha \gamma^{ij} U[3 + j] - \beta^i\f]
     * \frac{d}{dt}U[3 + i] &= -\partial_i\alpha + \left(\gamma^{kj} U[3 + k]
     * \partial_j\alpha - \alpha K_{jk}\gamma^{jl}\gamma^{km}U[3+l]U[3+m]\right) U[3
     * + i]\\ & +
     * \frac{1}{2}\alpha\gamma^{jl}\gamma^{km}U[3+l]U[3+m]\partial_i\gamma{jk} + U[3
     * + j] \partial_i\beta^j
     * \dtfac{d}{dt} U[6] = \alpha K_{jk}U[3 + l]U[3 + m]\gamma^{lj}\gamma^{mk}
     * - U[3+l]\gamma^{lj}\partial_j\alpha
     * \f}
     * 
     * with $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$ (using zero-indexing) with $\rho$ being added
     * for eventual implementation of optical depth calculation along geodesic and $delrsn$ being the deletion
     * reason for the particle if applicable (see \ref DelReason). The velocity and energy variables are defined by
     * $p^\mu=E(n^\mu+V^\nu)$ and $n^\muV_\mu=0$ with the photon's 4-momentum $p$ and $n^\mu=\alpha^{-1}(1,-\beta^i)
     * being the 4-velocity of the Eulerian observer.
     * 
     * @param iteration Current iteration number
     * @param index Image index of current particle (see \ref fill_photon_data_standard_camera())
     * @param u Array containing the first argument of $f(U, t)$ for $k_1$, $k_2$, $k_3$, and $k_4$ defined above with $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$
     * @param lapse The lapse variabe ($\alpha$) for the 3+1 spacetime decomposition
     * @param shift The shift variabe ($\beta^i$) for the 3+1 spacetime decomposition
     * @param metric The spatial metric variabe ($\gamma_{ij}$) for the 3+1 spacetime decomposition
     * @param curv The extrinsic curvature variabe ($K_{ij}$) for the 3+1 spacetime decomposition
     * @param rho The gas density variable used to calculate optical depth along geodesic (currently unused)
     * @param dx $\Delta x$ for refinement level of the current particle container
     * @param lev Refinement level of the current particle container
     * @param plo0 Real-valued vector of lower bounds of entire grid
     * @param phi0 Real-valued vector of upper bounds of entire grid
     * @param lower_valid_index Lower bounds of valid indices into global grid arrays
     * @param upper_valid_index upper bounds of valid indices into global grid arrays
     * 
     * \return Output vector of variables $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$
     * 
     * \see evolve_kn()
     * \see interpolate_array()
     * \see d_interpolate_array()
     * \see check_validity()
     * \see SMatVecMul()
     * \see VecVecMul()
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
    amrex::GpuArray<CCTK_REAL, 9> compute_rhs(
        const int iteration,
        const int index,
        const amrex::GpuArray<CCTK_REAL, 9> &u,
        amrex::Array4<CCTK_REAL const> const &lapse,
        const amrex::Array4<CCTK_REAL const> &shift,
        const amrex::Array4<CCTK_REAL const> &metric,
        const amrex::Array4<CCTK_REAL const> &curv,
        const amrex::Array4<CCTK_REAL const> &rho,
        const amrex::GpuArray<double, 3> &dx,
        const int lev,
        const amrex::GpuArray<double, 3> &plo0,
        const amrex::GpuArray<double, 3> &phi0,
        const amrex::GpuArray<int, 3> &lower_valid_index,
        const amrex::GpuArray<int, 3> &upper_valid_index);
    
    
    /**
     * \brief Evolve particles by one RK4 substep
     * 
     * The differential equation being solved is $\frac{dU}{dt} = f\left(U, t\right)$, and thus
     * for $U_n(t=t_0+\Delta t)$, $U_{n+1}=U_n+\frac{\Delta t}{6}(k_1+2k_2+3k_3+k_4)$ with
     * $k_1=f(U_n                , t_n           )$,
     * $k_2=f(U_n + k_1\Delta_t/2, t_n+\Delta t/2)$,
     * $k_3=f(U_n + k_2\Delta_t/2, t_n_\Delta t/2)$, and
     * $k_4=f(U_n + k_3\Delta_t  , t_n+\Delta t  )$.
     * 
     * In this case, U(t) is a vector of the variables $U(t)={x^i, v_i, \ln E}$ to evolve the geodesic equations
     * that the photons parametarize with $t$. These variables are functions of the 3+1 metric quantities, which 
     * themselves are time-dependant functions. Thus, new metric quantities must be found between each substep of
     * RK4 if metric is time-dependant.
     * 
     * Since new metric quantities must be found between substeps, the previous values of $k$ and the initial
     * value of $U$ for the iteration are stored in the particle data structure (see \ref RaytracingPhotonsData).
     * 
     * @param k Whether current substep is $k_1$, $k_2$, $k_3$, or $k_4$ (thus $k$ is 1, 2, 3, or 4, not zero)
     * @param iteration Current iteration number for simulation
     * @param lapse The lapse variabe ($\alpha$) for the 3+1 spacetime decomposition
     * @param shift The shift variabe ($\beta^i$) for the 3+1 spacetime decomposition
     * @param metric The spatial metric variabe ($\gamma_{ij}$) for the 3+1 spacetime decomposition
     * @param curv The extrinsic curvature variabe ($K_{ij}$) for the 3+1 spacetime decomposition
     * @param rho The gas density variable used to calculate optical depth along geodesic (currently unused)        
     * @param lev Refinement level of the current particle container
     * @param max_energy \ref max_energy parameter defining where to terminate photons if they get too close to a horizon
     * @param dt $\Delta t$ for the current iteration
     * @param bounds A \ref PhotonBounds object containing the grid bounds for the simulation
     * 
     * \see compute_rhs()
     * \see ParticlesEvolveKNHelper()
     * \see check_bounds()
     */
    void evolve_kn(
        const int k,
        const int iteration,
        const amrex::MultiFab &lapse,
        const amrex::MultiFab &shift,
        const amrex::MultiFab &metric,
        const amrex::MultiFab &curv,
        const amrex::MultiFab &rho,
        const int &lev,
        const CCTK_REAL max_energy,
        const CCTK_REAL dt,
        const PhotonBounds &bounds);
    
    /** 
     * \brief Checks bounds of current photon, including horizon
     * 
     * Checks bounds of current photon, including the horizon check (see \ref check_horizon()).
     * If the current particle is out of bounds, return the deletion reason (see \ref DelReason)
     * which flags particle for deletion in \ref evolve_kn(), otherwise return 0. Uses particle state 
     * vector $U$ discussed in \ref compute_rhs().
     * 
     * @param u Array containing the current particle's state with $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$
     * @param plo0 Real-valued vector of lower bounds of entire grid
     * @param phi0 Real-valued vector of upper bounds of entire grid
     * @param dx $\Delta x$ for refinement level of the current particle container
     * @param max_energy \ref max_energy parameter defining where to terminate photons if they get too close to a horizon
     * @param lapse_array The lapse variabe ($\alpha$) for the 3+1 spacetime decomposition
     * @param bounds A \ref PhotonBounds object containing the grid bounds for the simulation
     * 
     * \return The deletion reason of the particle (0 if the particle should not be deleted)
     * 
     * \see evolve_kn()
     * \see check_horizon()
     * \see interpolate_array()
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
    CCTK_REAL check_bounds(
        const amrex::GpuArray<CCTK_REAL, 9> u,
        const amrex::GpuArray<double, 3> &plo0,
        const amrex::GpuArray<double, 3> &phi0,
        const amrex::GpuArray<double, 3> &dx,
        amrex::Array4<CCTK_REAL const> const &lapse_array,
        CCTK_REAL max_energy,
        const PhotonBounds &bounds);
    
    /**
     * \brief Checks to see that the current particle state has only finite values
     * 
     * Checks that each variable in $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$ (see \ref compute_rhs())
     * and each value calculated by \ref compute_rhs()
     * is finite. If not, return the corresponding deletion reason (see \ref DelReason). Otherwise, return 0.
     * 
     * @param rhs Variable vector returned by \ref compute_rhs()
     * @param u Variable state vector $U={x, y, z, v_x, v_y, v_z, \ln E, \rho, delrsn}$
     * @param index Particle index in image (see \ref fill_photon_data_standard_camera())
     * 
     * \return Deletion reason for particle, 0 if particle is valid.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
    CCTK_REAL check_validity(
        const amrex::GpuArray<CCTK_REAL, 9> rhs,
        const amrex::GpuArray<CCTK_REAL, 9> u,
        const int index);
    
    /**
     * \brief Check to see if each photon is too close to the horizon.
     * 
     * For a photon with four-velocity $p$, the photon's $p^t$ grows asyptotically as it approaches a horizon.
     * To detect this behavoir and ensure no photon actually falls into the horizon, define a maximum energy
     * $E_{max}$ given by the \ref max_energy parameter such that the photon is deleted if $p^0> E_{max}$.
     * Since $\ln E$ is stored instead of $p^t$, $p^t=e^{\ln E}/\alpha$. Flag the particle for deletion if 
     * $p^0> E_{max}$.
     * 
     * @param lapse The lapse variabe ($\alpha$) for the 3+1 spacetime decomposition
     * @param lev Refinement level of the current particle container
     * @param max_energy The maximum energy for the horizon check given by \ref max_energy
     * 
     * \see CheckHorizonAndBannedRegions()
     * \see max_energy
     * \see interpolate_array()
     */
    void check_horizon(
        const amrex::MultiFab &lapse,
        const int &lev,
        const CCTK_REAL max_energy);
    
    /** 
     * \brief Calculate conserved quantities of the Kerr metric
     * 
     * Calculates the quantities $p_t$, $L_z$, and $v_iv^i$ for each particle with $p$ being the photon's four momentum.
     * These values are only conserved in Kerr spacetimes. To save memory, these values are stored in the 
     * U[0], U[1], and U[2] variables (see \ref RaytracingPhotonsData) normally used as placeholders between RK4 
     * substeps (see \ref evolve_kn()), and thus is output via \ref ParticlesPrint().
     * 
     * @param lapse The lapse variabe ($\alpha$) for the 3+1 spacetime decomposition
     * @param shift The shift variabe ($\shift^i$) for the 3+1 spacetime decomposition
     * @param metric The spatial metric variabe ($\gamma_{ij}$) for the 3+1 spacetime decomposition
     * @param lev Refinement level of the current particle container
     * 
     * \see interpolate_array()
     * \see CalculateKerrConserved()
     */
    void calculate_kerr_conserved_quantities(
        const amrex::MultiFab &lapse,
        const amrex::MultiFab &shift,
        const amrex::MultiFab &metric,
        const int &lev);
    
    /**
     * \brief Delete particles if they are inside the specified banned zones
     * 
     * Using the parameters banned_regions, and region_n_radius/region_n_position for n 1-10 from \ref BaseParticlesContainer and \ref region_n_a
     * from RaytracingX, up to banned regions of the outer horizon of a Kerr BH in Kerr-Schild coordinates are defined. If the particle is within the
     * distance $r=<\frac{r_s+\sqrt{r_s^2-4a^2}}{2}$ with $R^2=(x-x_{BH})^2+(y-y_{BH})^2+(z-z_{BH})^2$ and $r=\frac{\sqrt{R^2-a^2+\sqrt{(R^2-a^2)^2+4a^2z_{BH}^2}}{2}}$
     * and $r_s=2M$.
     * 
     * @param level Current refinement level
     * @param zones Number of banned regions
     * @param x Array containing banned zone x posiitons
     * @param y Array containing banned zone y posiitons
     * @param z Array containing banned zone z posiitons
     * @param radius Array containing banned zone Schwarzschild radius ($r_s=2M)
     * @param a z Array containing banned zone Kerr spin parameters
     * 
     * \see CheckHorizonAndBannedRegions()
     */
    void check_banned_zones(
        const int &level, 
        const CCTK_INT4 &zones,
        const CCTK_REAL (&x)[10], 
        const CCTK_REAL (&y)[10],
        const CCTK_REAL (&z)[10],
        const CCTK_REAL (&radius)[10],
        const CCTK_REAL (&a)[10]);
    
    /**
     * \brief Normalize particle velocity
     * 
     * Normalize particle velocity
     * 
     * Normalizes particle velocity such that $p_\mu p^\mu=1$ with $p$ being the particle's four-momemntum. For details on 3+1
     * decomposition of geodesic equations, see \ref compute_rhs().
     * 
     * @param metric Spatial metric $\gamma_{ij} grid array$
     * @param level Current refinement level
     */
    void normalize_velocity( //for definition and comments, see RaytracingContainerManagers.tpp
        const amrex::MultiFab &metric,
        const int level);

    //this evolve function is necessary as an override to extend the BaseParticlesContainer class, but should not be used.
    void evolve(
        const amrex::MultiFab &lapse,
        const amrex::MultiFab &shift,
        const amrex::MultiFab &metric,
        const amrex::MultiFab &curv, const CCTK_REAL &dt,
        const int &lev)
    {
        CCTK_ERROR("This evolve method should not be used! Use the other one.");
        return;
    }
};

}

/** 
 * \brief Initialize a photon according to camera
 * 
 * Initializes a photon according to camera specified by user-given
 * parameters. For information on implementation, see \ref camera_initializer().
 * 
 * @param particle_tile Current particle tile
 * @param local_particle_id Number of particle created on this tile, between 0 and total number of particles for this tile
 * @param next_id AMReX particle ID number given by NextID() inhereted from AMReX particles
 * @param int_params Array of integer parameters passed into the function (see \ref setup_camera_initializer_ints())
 * @param real_params Array of real-valued parameters passed into the function (see \ref setup_camera_initializer_reals())
 * @param local_offset Offset to local_particle_id to convert to particle ID in image space (see \ref camera_initializer)
 * 
 * \see camera_initializer()
 * \see setup_camera_initializer_ints()
 * \see setup_camera_initializer_reals()
 * \see ParticlesInit()
 * \see fill_photon_data_camera_out_of_grid()
*/
template <typename StructType, typename ParticleTile>
void fill_photon_data_standard_camera(
    ParticleTile& particle_tile,
    const CCTK_INT local_particle_id,
    const CCTK_INT next_id,
    const CCTK_INT* int_params,
    const CCTK_REAL* real_params,
    const int local_offset);

/** 
 * \brief Initialize a photon according to camera
 * 
 * Used when the camera is outside the grid and \ref extended_camera is true.
 * Initializes a photon according to camera specified by user-given
 * parameters using a flat metric. The particles are then accelerated along straight
 * trajectories until they are all inside the grid. See \ref extended_camera for more
 * information. For additional information on implementation, see \ref camera_initializer().
 * 
 * @param particle_tile Current particle tile
 * @param local_particle_id Number of particle created on this tile, between 0 and total number of particles for this tile
 * @param next_id AMReX particle ID number given by NextID() inhereted from AMReX particles
 * @param int_params Array of integer parameters passed into the function (see \ref setup_camera_initializer_ints())
 * @param real_params Array of real-valued parameters passed into the function (see \ref setup_camera_initializer_reals())
 * @param local_offset Offset to local_particle_id to convert to particle ID in image space (see \ref camera_initializer)
 * 
 * \see camera_initializer()
 * \see setup_camera_initializer_ints()
 * \see setup_camera_initializer_reals()
 * \see ParticlesInit()
 * \see fill_photon_data_standard_camera()
*/
template <typename StructType, typename ParticleTile>
void fill_photon_data_camera_out_of_grid(
    ParticleTile& particle_tile,
    const CCTK_INT local_particle_id,
    const CCTK_INT next_id,
    const CCTK_INT* int_params,
    const CCTK_REAL* real_params,
    const int local_offset);

/**
 * \brief Initializes photons according to camera parameters specified by user
 * 
 * Initializes each photon according to camera specified by user-given
 * parameters following \link https://arxiv.org/pdf/1410.7775 Bohn et al. (2015) \endlink.
 * Since this must be called by \ref initialize(), the its arguments must only be the particle
 * container, a real-valued array, and an integer array, hence the use of \ref setup_camera_initializer_reals()
 * and \ref setup_camera_initializer_ints() (see \ref DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS).
 * 
 * Each pixel has an index $p_{idx}=i*n_{width}+j$ with $n_{width}$ being the number
 * of pixels across the width of the image, $p_{idx} being the 1D pixel index, and
 * $i$ and $j$ being the 2D indices across the with and height of the image respectively.
 * The indices are defined such that:
 * @li $(i,j) = (0, 0)$ corresponds to the upper-left corner of the image.
 * @li $(i,j) = (0, n_{width}-1)$ corresponds to the upper-right corner of the image.
 * @li $(i,j) = (n_{height}-1, 0)$ corresponds to the lower-left corner of the image.
 * @li $(i,j) = (n_{height}-1, n_{width}-1)$ corresponds to the lower-right corner of the image.
 * Note that these indices are incosistent with \link https://arxiv.org/pdf/1410.7775 Bohn et al. (2015) \endlink.
 * This was done such that the indices used here match the convention commonly
 * used in computer graphics.
 * 
 * Following \link https://arxiv.org/pdf/1410.7775 Bohn et al. (2015) \endlink, $\xi$,
 * the 4-vector parallel to the geodesic that the photon will travel along, must be
 * constructed. The first step is to find the initial velocity of the photon, disregarding
 * its magnitude until the end. The process will explained through a visualization for
 * non-relativistic Cartesian geometry, and the part that generalizes to  general spacetime.
 * will follow after. Imagine that the image is a rectangle at a distance $d$ from the
 * camera position with a width $w$ given by the horizontal field-of-view parameter $\alpha_h$
 * as $\tan\frac{\alpha_h}{2}}=\frac{w/2}{d}$ and a height $h$ given by the vertical
 * field-of-view $\alpha_v$ as $\tan\frac{\alpha_v}{2}}=\frac{h/2}{d}$.
 * For pixel $p_{i,j}$, initial velocity of the corresponding photon must be parallel to the
 * vector $v_{i,j}=\vec{x}_{i,j}-\vec{x}_{camera}$ with $vec{x}_{i,j}$ being the position of the middle
 * of pixel $p_{i,j}$ and $vec{x}_{camera}$ being the position of the camera. Next, define the coordinate
 * system with the 3D orthonormal vectors:
 * @li $\hat{e_1}$ being the direction from the camera to the center of the image.
 * @li $\hat{e_2}$ being the direction from the image center to the center of the upper border of the image.
 * @li $\hat{e_3}$ being the direction from the image center to the center of the right border of the image.
 * Thus,
 * 
 * $v_{i,j}=d(\hat{e_1} - b_{adj}(j)\hat{e_2} + a_{adj}(i)\hat{e_3})$
 * 
 * with $a_{adj}=\left(\frac{2(i+0.5)}{n_width}-1\right)\tan\frac{\alpha_h}{2}
 * and $b_{adj}=\left(\frac{2(j+0.5)}{n_height}-1\right)\tan\frac{\alpha_v}{2}.
 * This essentially converts the range of $i$ being $[0,n_{width}]$ to a range of
 * $[-w/2,w/2]$, except slightly smaller, as the photons need to come from the cell
 * centers, hence the $0.5$. Note that the range for $\hat{e_2}$ is reversed due to the convention
 * of starting at the upper-left corner. 
 * 
 * Since the photons are being evolved backwards in time, 
 * the velocity of the photon must actually point in the opposite direction such that the photon
 * intersects the center of the cell when evolved backwards. Thus, the quantity actually used is
 * 
 * $d(-\hat{e_1} + b_{adj}(j)\hat{e_2} - a_{adj}(i)\hat{e_3})$.
 * 
 * For the relativistic case, the process is very similar. Define the orthonormal basis
 * @li $e_0$ being the direction of the camera's worldline
 * @li $e_1$ being roughly the direction from the camera to the center of the image.
 * @li $e_2$ being roughly the direction from the image center to the center of the upper border of the image.
 * @li $e_3$ being roughly the direction from the image center to the center of the right border of the image.
 * 
 * The process to find these is shown in \ref setup_camera_initializer_reals(). With these,
 * 
 * $\xi_{i,j}^\mu=Ce_0^\mu-e_1^\mu+b_{adj}(j)e_2^\mu-a_adj(i)e_3^\mu$
 * 
 * with $a_{adj}(i)$ and $b_{adj}(j)$ being identical to the forms given in the non-relativistic 3D
 * thought experiment and $C=\sqrt{1+b_{adj}^2+a_{adj}^2}$ being a normalization constant. $\xi$ is merely
 * proportional photon 4-velocity $p^\mu=q\xi^\mu$. Thus, to initialize the particle, $x(i,j)^k=x^k=\vec{x}_camera^k$
 * is used for the initial position and $(v(i,j)_k=\frac{\xi_k}{\alpha \xi_t}$ with $\alpha$ as the lapse
 * from the standard 3+1 spacetime decomposition.
 * 
 * This information is used to fill in the photon data structure (see \ref RaytracingPhotonsData)
 * with the data appropriate for each pixel.
 * 
 * If \ref extended_camera is true and the camera is out of the grid bounds, then the metric is assumed
 * approximately Minkowski. The photons are evolved in straight lines until all are within the grid bounds
 * (see \ref get_starting_time()). This uses \ref fill_photon_data_camera_out_of_grid() to initialize each photon.
 * Otherwise, \ref fill_photon_data_standard_camera() is used.
 *
 * @param pc Current particle container
 * @param real_params Real-valued array that contains necessary parameters (see \ref setup_camera_initializer_reals())
 * @param int_params Integer array that contains necessary parameters (see \ref setup_camera_initializer_ints())
 * 
 * \see setup_camera_initializer_reals()
 * \see setup_camera_initializer_ints()
 * \see initialize()
 * \see ParticlesInit()
 * \see fill_photon_data_camera_out_of_grid()
 * \see fill_photon_data_standard_camera()
 */
template <typename StructType, typename ParticleContainerClass>
void camera_initializer(
    ParticleContainerClass &pc,
    const CCTK_REAL *real_params,
    const CCTK_INT *int_params);

/**
 * \brief Sets up necessary real-valued information for \ref camera_initializer()
 * 
 * Fills array real_params with real-valued parameters needed for \ref camera_initializer().
 * This array must be used because \ref initialize() requires \ref camera_initializer() to
 * only have certain arugments, so necessary parameters must be passed in through an array.
 * 
 * This array contains:
 * @li $g_\mu\nu\rightarrow\text(real_params[0-9])$, the metric at the camera position (see \ref Metric, \ref interpolateMetricAtPoint()).
 * @li $e_0^\mu\rightarrow\text(real_params[10-13])$.
 * @li $e_1^\mu\rightarrow\text(real_params[14-17])$.
 * @li $e_2^\mu\rightarrow\text(real_params[18-21])$.
 * @li $e_4^\mu\rightarrow\text(real_params[22-25])$.
 * @li The horizontal field-of-view in radians, $\alpha_h\rightarrow\text(real_params[26])$, see \ref horizontal_fov.
 * @li The vertical field-of-view in radians, $\alpha_v\rightarrow\text(real_params[27])$, see \ref vertical_fov.
 * @li The 3+1 spacetime decomposition lapse $\alpha\rightarrow\text(real_params[28])$.
 * @li $\text{camera_pos[0-2]}\rightarrow\text{real_params[29-31]}$, see \ref camera_pos.
 * @li The bounds, either of the grid or of the specified bounds $\text{bounds.arr[0-5]}\rightarrow\text{real_params[32-37]}$ (see \ref extended_camera, \ref PhotonBounds)
 * 
 * For \ref camera_initializer(), the camera's basis vectors must be found. This is done following
 * \link https://arxiv.org/pdf/1410.7775 Bohn et al. (2015) \endlink. Define the orthonormal basis
 * @li $e_0$ being the direction of the camera's worldline
 * @li $e_1$ being roughly the direction from the camera to the center of the image.
 * @li $e_2$ being roughly the direction from the image center to the center of the upper border of the image.
 * @li $e_3$ being roughly the direction from the image center to the center of the right border of the image.
 * 
 * To find these from the given 3-vectors \ref camera_pos ($\vec{x_{camera}}), \ref camera_dir (\vec{v}_{dir}) \ref camera_up (\vec{v_up}), and
 * \ref camera_vel ($\vec{v}_camera$), start with $e_0$. Since the 4-velocity of the camera $u^/mu$ must follow
 * $u_\mu u^\mu=-1$, $u^t$ can be found by solving $u_\mu u^\mu=-1 with $u^i=\vec{v}_camera^i$ (see \ref getTimeComponentOf4Velocity()).
 * Define 'guesses' for $e_0$ through $e_2$ as 
 * @li $u_0^\mu=u^\mu$
 * @li $u_1^\mu=(0, \vec{v}_{dir}^i)$
 * @li $u_2^\mu=(0, \vec{v}_{up}^i)$
 * 
 * The Gram-Schmidt process (see \ref gramSchmidt process) is then used to find $e_0$, $e_1$, and $e_2$ in order.
 * These are used to find ${e_3}_\rho=\epsilon_{\lambda\mu\nu\rho}{e_0}^\lambda{e_1}^\mu{e_2}^\nu$ with
 * $\epsilon_{\lambda\mu\nu\rho}$ being the Levi-Cevita tensor (see \ref generalizedCrossProduct()).
 * 
 * If camera_out_of_grid is true, then spacetime is assumed to be approximately Minkowski,
 * and the bounds are the grid bounds, otherwise they are the specified bounds (if applicable, see
 * \ref use_custom_bounds). See \ref extended_camera
 * and \ref camera_initializer() for more information on when this is used.
 * 
 * @param real_params A real-valued array to be filled with parameters necessary for \ref camera_initializer()
 * @param camera_out_of_grid Boolean equal to whether the camera is inside the grid or not
 * @param bounds A \ref PhotonBounds object containing either the grid bounds or the specified bounds
 * 
 * \see camera_initializer()
 * \see gramScmidtProcess()
 * \see generalizedCrossProduct()
 * \see extended_camera
 * \see DEFINE_VARIABLES_FROM_INT_PARAMS_AND_REAL_PARAMS
 */
void setup_camera_initializer_reals(
    CCTK_ARGUMENTS,
    CCTK_REAL* real_params,
    const bool camera_out_of_grid,
    const PhotonBounds bounds);

/**
 * \brief Sets up necessary integer information for \ref camera_initializer()
 * 
 * Fills array real_params with integer parameters needed for \ref camera_initializer().
 * This array must be used because \ref initialize() requires \ref camera_initializer() to
 * only have certain arugments, so necessary parameters must be passed in through an array.
 * Some parameters are booleans stored as ints to they can be passed. If true, the value is 1,
 * if false the value is 0.
 * 
 * Contains:
 * @li $n_{width}\rightarrow\text{int_params}[0]$, see \ref num_pixels_width.
 * @li $n_{height}\rightarrow\text{int_params}[1]$, see \ref num_pixels_height.
 * @li 2 if camera is outside grid bounds, otherwise boolean $\text{camera out of specified bounds}\rightarrow\text{int_params}[2]$, see \ref extended_camera.
 * @li Boolean $p_t\text{, }L_z\text{, and }v_iv^i\text{ should be calculated}\rightarrow\text{int_params}[3]$, see \ref calculate_kerr_conserved_quantities, \ref calculate_kerr_conserved_quantities().
 * @li Boolean $\text{the fast light approximation is used}\rightarrow\text{int_params[4]}$
 * 
 * @param int_params An integer array to be filled with parameters necessary for \ref camera_initializer()
 * @param camera_out_of_bounds Boolean equal to whether the camera is inside the specified bounds or not
 * @param camera_out_of_grid Boolean equal to whether the camera is inside the grid or not
 */
void setup_camera_initializer_ints(
    CCTK_ARGUMENTS,
    CCTK_INT* int_params,
    const bool camera_out_of_bounds,
    const bool camera_out_of_grid);

/**
 * \brief Get the initial time needed for photons to enter the valid region
 * 
 * If \ref extended_camera is true and the camera is out of bounds, the photons are evolved
 * along straight-line paths until all photons are inside the bounds. This function checks 
 * that the straight-line paths of the photons intersect the bounds. If that check passes,
 * then the maximum time for any individual photon to intersect the grid bounds is returned.
 * The check is calculated via \ref rayBoxIntersection().
 * 
 * Since only a static box for the bounds and a static camera with a
 * rectangular view frustrum are checked, the only photons that could be extremal,
 * either by missing the box or having the maximum time it takes to reach the box, 
 * are the corners. Thus, only the corners are checked.
 * 
 * @param bounds The bounds with which to check the photons against
 * 
 * \return The maximum time for a photon to reach the bounds
 * 
 * \see rayBoxIntersection()
 * \see setup_camera_initializer_reals()
 * \see gramSchmidtProcess()
 * \see PhotonBounds
 * \see extended_camera
 */
CCTK_REAL get_starting_time(
    CCTK_ARGUMENTS,
    PhotonBounds bounds);

/**
 * \brief Checks camera direction to make sure it intersects bounds
 * 
 * Alias of \ref get_starting_time().
 * 
 * \see get_starting_time()
 */
CCTK_REAL check_camera_direction(
    CCTK_ARGUMENTS,
    PhotonBounds bounds)
{
    return get_starting_time(CCTC_PASS_CTOC, bounds);
}

#include "RaytracingContainerUtils.tpp"
#include "RaytracingContainerManagers.tpp"
#include "RaytracingContainerRK4.tpp"

#endif