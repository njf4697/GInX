/**
 * \file RaytracingContainerRK4.tpp
 * 
 * \brief Contains the \ref RaytracingContainer methods that handle the Runge-Kutte calculations
 * 
 * Defines certain methods from the \ref RaytracingContainer class. The particles in the container have parameters
 * given in \ref RaytracingPhotonsData. Information on method and usage given in \ref RaytracingContainer.hxx.
 */

using namespace RaytracingX;

template <typename StructType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
amrex::GpuArray<CCTK_REAL, 9>
RaytracingParticlesContainer<StructType>::compute_rhs(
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
    const amrex::GpuArray<int, 3> &lower_valid_bounds,
    const amrex::GpuArray<int, 3> &upper_valid_bounds)
{
    //particle state vector -> {x, y, z, v_x, v_y, v_z, E, \tau, del_rsn}
    //deletion reason included to mark if the praticle should be deleted,
    //and if so, why
    amrex::GpuArray<CCTK_REAL, 9> rhs = {0., 0., 0., 0., 0., 0., 0., 0., 0.};

    //get grid array index for interpolation based on particle position
    const long int i0 = get_interpolation_center(u[0], plo0[0], phi0[0], dx[0]);
    const long int j0 = get_interpolation_center(u[1], plo0[1], phi0[1], dx[1]);
    const long int k0 = get_interpolation_center(u[2], plo0[2], phi0[2], dx[2]);

    //make sure index is valid, this check should always pass, but acts as a stopgap to prevent out of bounds reads
    if (!(interp_index_is_in_bounds(i0, j0, k0, lower_valid_bounds, upper_valid_bounds)))
    {
        rhs[Uidx::del_rsn] = DelReason::FAILED_INTERP;
        return rhs;
    }

    //interpolate grid array at particle position, also gets spatial derivatives if applicable
    CCTK_REAL lapse_x;
    amrex::GpuArray<CCTK_REAL, 3> d_lapse_x;
    GInX::d_interpolate_array<5>(lapse_x, d_lapse_x, lapse, i0, j0, k0, u[0], u[1], u[2], dx, plo0);
    amrex::GpuArray<CCTK_REAL, 3> shift_x;
    amrex::GpuArray<amrex::GpuArray<CCTK_REAL, 3>, 3> d_shift_x;
    GInX::d_interpolate_array<5>(shift_x, d_shift_x, shift, i0, j0, k0, u[0], u[1], u[2], dx, plo0);
    amrex::GpuArray<CCTK_REAL, 6> gamma_x;
    amrex::GpuArray<amrex::GpuArray<CCTK_REAL, 6>, 3> d_gamma_x;
    GInX::d_interpolate_array<5>(gamma_x, d_gamma_x, metric, i0, j0, k0, u[0], u[1], u[2], dx, plo0);
    amrex::GpuArray<CCTK_REAL, 6> curv_x;
    GInX::interpolate_array<5>(curv_x, curv, i0, j0, k0, u[0], u[1], u[2], dx, plo0);
    CCTK_REAL rho_x;
    GInX::interpolate_array<5>(rho_x, rho, i0, j0, k0, u[0], u[1], u[2], dx, plo0);

    //compute the inverse of the spatial metric and raise velocity
    const CCTK_REAL inv_det_gamma = INV_DET_GAMMA(gamma_x);
    const amrex::GpuArray<CCTK_REAL, 6> gamma_inv_x = INV_GAMMA(gamma_x, inv_det_gamma);
    const amrex::GpuArray<CCTK_REAL, 3> V_down = {u[Uidx::vx], u[Uidx::vy], u[Uidx::vz]};
    const amrex::GpuArray<CCTK_REAL, 3> V_up = RAISE_SPATIAL(V_down, gamma_inv_x);

    //compute rhs for position and velocity for each dimension
    for (int i = 0; i < 3; i++)  //Uidx::x = 0, Uidx::x + 1 = Uidx::y = 1, etc. and Uidx::vx = 3, Uidx::vx + 1 = Uidx::vy = 4, etc.
    {
        //dx^i/dt        = \alpha*v^i      - \beta^i
        rhs[Uidx::x + i] = lapse_x*V_up[i] - shift_x[i];

        //dv_i/dx         = \partial_i\alpha 
        rhs[Uidx::vx + i] = -d_lapse_x[i]   
                         // + (v^j\partial_j\alpha
                            + (VecVecMul(d_lapse_x, V_up)
                         // - \alpha K_{jk}v^jv^k)v_i                                          
                            - lapse_x * VecVecMul(SMatVecMul(curv_x, V_up), V_up)) * V_down[i]
                         // + \alpha v^jv^k\partial_i\gamma_{jk}/2                            
                            + 0.5 * lapse_x * VecVecMul(SMatVecMul(d_gamma_x[i], V_up), V_up)
                         // + v_j\partial_i\beta^j    
                            + VecVecMul(V_down, d_shift_x[i]);
        //see Utilities.hxx in ParticlesSolverUtilities for details on VecVecMul and SMatVecMul
    }

    //compute the rhs for energy
    //d\ln E/dt    = v^iv^jK_{ij}                           - V^i\partial_i\alpha
    rhs[Uidx::lnE] =
        lapse_x * VecVecMul(SMatVecMul(curv_x, V_up), V_up) - VecVecMul(V_up, d_lapse_x);

    //compute the rhs for optical depth
    //TODO: implement optical depth
    //const CCTK_REAL ds = mag2_massless(dx[0], dx[1], dx[2], gamma_inv_x); not sure if this calculation is correct
    rhs[Uidx::tau] = 0.0; //(0.4 * cgs2cactusOpacity) * (rho_x * cgs2cactusDensity) * (ds / dt);

    //check to make sure nothing is NaN or infinite
    rhs[Uidx::del_rsn] = check_validity(rhs, u, index);

    return rhs;
}

//called for each RK4 substep to evolve particles 4 times
template <typename StructType>
void RaytracingParticlesContainer<StructType>::evolve_kn(
    const int k_n,
    const int iteration,
    const amrex::MultiFab &lapse,
    const amrex::MultiFab &shift,
    const amrex::MultiFab &metric,
    const amrex::MultiFab &curv,
    const amrex::MultiFab &rho,
    const int &lev,
    const CCTK_REAL max_energy,
    const CCTK_REAL dt,
    const PhotonBounds &bounds)
{
    //factors that differ depending on which RK4 substep is currently being calculated
    //grid arrays are 5 long to allow for 1-indexing and for an optimization in code readability when setting time if particle is out of bounds
    const CCTK_REAL rk_fac1[5] = {0.0, 0.0, 0.5, 0.5, 1.0}; //calculated at t for k1, t+0.5dt for k2 and k3, t_dt for k4
    const CCTK_REAL rk_fac2[5] = {0.0, 1./6., 1./3., 1./3., 1./6.}; //when adding terms, k2 and k3 are weighted higher

    //get global grid bounds
    const auto plo0 = this->Geom(0).ProbLoArray(); //lower
    const auto phi0 = this->Geom(0).ProbHiArray(); //upper

    //get dx based on refinement level
    const auto dx = this->Geom(lev).CellSizeArray();

    const CCTK_REAL m = this->mass;

    //sets up particles to be iterated over, but doesn't do the actual iteration (inherits from AMReX ParIter, see BaseParticleContainer.hxx)
    for (GInX::ParticleIterator<StructType> pti(*this, lev); pti.isValid(); ++pti)
    {   
        //get lower and upper valid indices for grid arrays
        const amrex::Box& box = lapse.box(pti.index());
        const amrex::GpuArray<int, 3> lower_valid_bounds = {box.smallEnd(0), box.smallEnd(1), box.smallEnd(2)};
        const amrex::GpuArray<int, 3> upper_valid_bounds = {box.bigEnd(0), box.bigEnd(1), box.bigEnd(2)};

        const int np = pti.numParticles();

        //get the information related to the velocities and energy
        auto &attribs = pti.GetAttributes();
        CCTK_REAL *AMREX_RESTRICT vels_x = attribs[StructType::vx].data();
        CCTK_REAL *AMREX_RESTRICT vels_y = attribs[StructType::vy].data();
        CCTK_REAL *AMREX_RESTRICT vels_z = attribs[StructType::vz].data();
        CCTK_REAL *AMREX_RESTRICT ln_energy = attribs[StructType::ln_E].data();
        CCTK_REAL *AMREX_RESTRICT tau = attribs[StructType::tau].data();            
        CCTK_REAL *AMREX_RESTRICT time = attribs[StructType::time].data();                 
        CCTK_REAL *AMREX_RESTRICT index = attribs[StructType::pixel_number].data();          
        CCTK_REAL *AMREX_RESTRICT deletion_reasons = attribs[StructType::deletion_reason].data();
        //the following are used to store initial particle state (U) and previous k between substeps
        CCTK_REAL *AMREX_RESTRICT U0 = attribs[StructType::U0].data(); 
        CCTK_REAL *AMREX_RESTRICT U1 = attribs[StructType::U1].data();
        CCTK_REAL *AMREX_RESTRICT U2 = attribs[StructType::U2].data();
        CCTK_REAL *AMREX_RESTRICT U3 = attribs[StructType::U3].data();
        CCTK_REAL *AMREX_RESTRICT U4 = attribs[StructType::U4].data();
        CCTK_REAL *AMREX_RESTRICT U5 = attribs[StructType::U5].data();
        CCTK_REAL *AMREX_RESTRICT U6 = attribs[StructType::U6].data();
        CCTK_REAL *AMREX_RESTRICT U7 = attribs[StructType::U7].data();
        CCTK_REAL *AMREX_RESTRICT k0 = attribs[StructType::k0].data();
        CCTK_REAL *AMREX_RESTRICT k1 = attribs[StructType::k1].data();
        CCTK_REAL *AMREX_RESTRICT k2 = attribs[StructType::k2].data();
        CCTK_REAL *AMREX_RESTRICT k3 = attribs[StructType::k3].data();
        CCTK_REAL *AMREX_RESTRICT k4 = attribs[StructType::k4].data();
        CCTK_REAL *AMREX_RESTRICT k5 = attribs[StructType::k5].data();
        CCTK_REAL *AMREX_RESTRICT k6 = attribs[StructType::k6].data();
        CCTK_REAL *AMREX_RESTRICT k7 = attribs[StructType::k7].data();
        auto *AMREX_RESTRICT particles = &(pti.GetArrayOfStructs()[0]);

        //get the array of each grid array
        auto const lapse_array = lapse.array(pti);
        auto const shift_array = shift.array(pti);
        auto const metric_array = metric.array(pti);
        auto const curv_array = curv.array(pti);
        auto const rho_array = rho.array(pti); // RaytracingX: Add optical depth.

        //needed for GPU
        auto self = this;

        fprintf(stderr, "(%f, %f, %f), (%f, %f, %f)", UNPACK6V(bounds.get()));

        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int i) noexcept
        {
            SKIP_DELETED_PARTICLES
            
            //define particle state arrays
            amrex::GpuArray<CCTK_REAL, 9> U; // {x, y, z, v_x, v_y, v_z, E \tau. delsrn}
            amrex::GpuArray<CCTK_REAL, 9> k; // k=dU/dt (sort of, as calculated by RK4) except for k[8] which will contain delrsn passed by compute_rhs
            if (k_n == 1) //if first substep
            {
                //set initial state
                U = { particles[i].pos(0), particles[i].pos(1), particles[i].pos(2),
                      vels_x[i],           vels_y[i],           vels_z[i],
                      ln_energy[i], tau[i], 0.0};
                //initialize previous k (will be overwritted)
                k = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            }
            else {
                //get previous state stored in particles (delrsn excluded since it should always be zero if particle is valid)
                U = {U0[i], U1[i], U2[i], U3[i], U4[i], U5[i], U6[i], U7[i], 0.0};
                //get previous k
                k = {k0[i], k1[i], k2[i], k3[i], k4[i], k5[i], k6[i], k7[i], 0.0};
            }

            //value of U that is passed into compute_rhs
            //f(U, t) = dU/dt
            //k1 = f(U          , t            )
            //k2 = f(U+0.5*dt*k1, t+0.5\Delta t)
            //k3 = f(U+0.5*dt*k2, t+0.5\Delta t)
            //k4 = f(U+    dt*k3, t   +\Delta t)
            amrex::GpuArray<CCTK_REAL, 9> U_tmp = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            U_tmp[Uidx::x] = U[Uidx::x]     + rk_fac1[k_n] * dt * k[Uidx::x];
            U_tmp[Uidx::y] = U[Uidx::y]     + rk_fac1[k_n] * dt * k[Uidx::y];
            U_tmp[Uidx::z] = U[Uidx::z]     + rk_fac1[k_n] * dt * k[Uidx::z];
            U_tmp[Uidx::vx] = U[Uidx::vx]   + rk_fac1[k_n] * dt * k[Uidx::vx];
            U_tmp[Uidx::vy] = U[Uidx::vy]   + rk_fac1[k_n] * dt * k[Uidx::vy];
            U_tmp[Uidx::vz] = U[Uidx::vz]   + rk_fac1[k_n] * dt * k[Uidx::vz];
            U_tmp[Uidx::lnE] = U[Uidx::lnE] + rk_fac1[k_n] * dt * k[Uidx::lnE];
            U_tmp[Uidx::tau] = U[Uidx::tau] + rk_fac1[k_n] * dt * k[Uidx::tau];
            U_tmp[Uidx::del_rsn] = k[Uidx::del_rsn];

            //make sure that this intermediary step is in bounds so no out-of-bounds array reads occur
            U_tmp[Uidx::del_rsn] = check_bounds(U_tmp, plo0, phi0, dx, lapse_array, max_energy, bounds);
            if (U_tmp[Uidx::del_rsn] != 0.0)
            {
              deletion_reasons[i] = U_tmp[Uidx::del_rsn];
              time[i] += rk_fac1[k_n-1] * dt; //previous k was the last valid t, so set the last valid particle time to that
              particles[i].id() = -1;
              return;
            }

            //store initial state
            if (k_n == 1) { 
              U0[i] = U[0];
              U1[i] = U[1];
              U2[i] = U[2];
              U3[i] = U[3];
              U4[i] = U[4];
              U5[i] = U[5];
              U6[i] = U[6];
              U7[i] = U[7];
            }
            
            //get k for current substep (k1, k2, k3, or k4)
            k = self->compute_rhs(iteration, index[i], U_tmp, lapse_array, shift_array, metric_array, curv_array, rho_array, dx, lev, plo0, phi0, lower_valid_bounds, upper_valid_bounds);
      
            particles[i].pos(0) += rk_fac2[k_n] * dt * k[Uidx::x];
            particles[i].pos(1) += rk_fac2[k_n] * dt * k[Uidx::y];
            particles[i].pos(2) += rk_fac2[k_n] * dt * k[Uidx::z];
            vels_x[i]           += rk_fac2[k_n] * dt * k[Uidx::vx];
            vels_y[i]           += rk_fac2[k_n] * dt * k[Uidx::vy];
            vels_z[i]           += rk_fac2[k_n] * dt * k[Uidx::vz];
            ln_energy[i]        += rk_fac2[k_n] * dt * k[Uidx::lnE];
            tau[i]              += rk_fac2[k_n] * dt * k[Uidx::tau];

            //store current k for next substep
            k0[i] = k[0];
            k1[i] = k[1];
            k2[i] = k[2];
            k3[i] = k[3];
            k4[i] = k[4];
            k5[i] = k[5];
            k6[i] = k[6];
            k7[i] = k[7];

            //after this are final cleanup and bounds checks, so only do this on last substep
            if (k_n != 4)
            {
              return;
            }

            //update last valid time
            time[i] += dt;

            //one last bounds check on resulting position
            U_tmp[Uidx::x] = particles[i].pos(0);
            U_tmp[Uidx::y] = particles[i].pos(1);
            U_tmp[Uidx::z] = particles[i].pos(2);
            U_tmp[Uidx::vx] = vels_x[i];
            U_tmp[Uidx::vy] = vels_y[i];
            U_tmp[Uidx::vz] = vels_z[i];
            U_tmp[Uidx::lnE] = ln_energy[i];
            U_tmp[Uidx::tau] = tau[i];
            U_tmp[Uidx::del_rsn] = k[Uidx::del_rsn];
            U_tmp[Uidx::del_rsn] = check_bounds(U_tmp, plo0, phi0, dx, lapse_array, max_energy, bounds);

            if (U_tmp[Uidx::del_rsn] != 0.0)
            {
              deletion_reasons[i] = U_tmp[Uidx::del_rsn];
              particles[i].id() = -1;
              return;
            }
      });
    }
}

template <typename StructType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
CCTK_REAL RaytracingParticlesContainer<StructType>::check_validity(
    const amrex::GpuArray<CCTK_REAL, 9> rhs,
    const amrex::GpuArray<CCTK_REAL, 9> u,
    const int index)
{
    CCTK_REAL deletion_reason = u[Uidx::del_rsn];

    //make sure everything is finite
    if (!(std::isfinite(rhs[Uidx::x]) &&
          std::isfinite(rhs[Uidx::y]) &&
          std::isfinite(rhs[Uidx::z]) &&
          std::isfinite(rhs[Uidx::vx]) &&
          std::isfinite(rhs[Uidx::vy]) &&
          std::isfinite(rhs[Uidx::vz]) &&
          std::isfinite(rhs[Uidx::lnE]) &&
          std::isfinite(rhs[Uidx::tau])))
    {
        CCTK_VWARN(CCTK_WARN_ALERT, "RHS for particle %d invalid outside of horizon, du/dt=(x, y, z, v_x, v_y, v_z, ln_E, tau)=(%f, %f, %f, %f, %f, %f, %f, %f), u=(%f, %f, %f, %f, %f, %f, %f, %f)",
            index, 
            rhs[Uidx::x], rhs[Uidx::y], rhs[Uidx::z], rhs[Uidx::vx], rhs[Uidx::vy], rhs[Uidx::vz], rhs[Uidx::lnE], rhs[Uidx::tau],
            u[Uidx::x], u[Uidx::y], u[Uidx::z], u[Uidx::vx], u[Uidx::vy], u[Uidx::vz], u[Uidx::lnE], u[Uidx::tau]);
        deletion_reason = DelReason::NONFINITE;
    }

    return deletion_reason;
}

template <typename StructType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CCTK_ATTRIBUTE_ALWAYS_INLINE
CCTK_REAL RaytracingParticlesContainer<StructType>::check_bounds(
    const amrex::GpuArray<CCTK_REAL, 9> u,
    const amrex::GpuArray<double, 3> &plo,
    const amrex::GpuArray<double, 3> &phi,
    const amrex::GpuArray<double, 3> &dx,
    amrex::Array4<CCTK_REAL const> const &lapse_array,
    CCTK_REAL max_energy,
    const PhotonBounds &bounds)
{
    if (u[Uidx::x] > bounds.get_xmax())
    {
        return DelReason::XHI;
    }
    if (u[Uidx::x] < bounds.get_xmin())
    {
        return DelReason::XLO;
    }
    if (u[Uidx::y] > bounds.get_ymax())
    {
        return DelReason::YHI;
    }
    if (u[Uidx::y] < bounds.get_xmin())
    {
        return DelReason::YLO;
    }
    if (u[Uidx::z] > bounds.get_zmax())
    {
        return DelReason::ZHI;
    }
    if (u[Uidx::z] < bounds.get_xmin())
    {
        return DelReason::ZLO;
    }
    if (u[Uidx::tau] >= 1.0)
    {
        return DelReason::PHOTOSPHERE;
    }

    //get grid array index for interpolation based on particle position
    const long int i0 = get_interpolation_center(u[0], plo[0], phi[0], dx[0]);
    const long int j0 = get_interpolation_center(u[1], plo[1], phi[1], dx[1]);
    const long int k0 = get_interpolation_center(u[2], plo[2], phi[2], dx[2]);

    //interpolate grid array at particle position
    CCTK_REAL lapse;
    GInX::interpolate_array<5>(lapse, lapse_array, i0, j0, k0, u[0], u[1], u[2], dx, plo);

    //check the max energy bound
    if (u[Uidx::lnE] > log(max_energy * lapse))
    {
        return DelReason::HORIZON;
    }

    return u[Uidx::del_rsn];
}