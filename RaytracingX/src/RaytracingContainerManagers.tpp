/**
 * \file RaytracingContainerManagers.tpp
 * 
 * \brief Contains the \ref RaytracingContainer methods that handle particle termination and other useful calculations
 * 
 * Defines certain methods from the \ref RaytracingContainer class. The particles in the container have parameters
 * given in \ref RaytracingPhotonsData. Information on method and usage given in \ref RaytracingContainer.hxx.
 */
using namespace RaytracingX;

template <typename StructType>
void RaytracingParticlesContainer<StructType>::check_horizon(
    const amrex::MultiFab &lapse,
    const int &lev,
    const CCTK_REAL max_energy)
{
    //get global grid bounds
    const auto plo0 = this->Geom(0).ProbLoArray(); //lower
    const auto phi0 = this->Geom(0).ProbHiArray(); //upper

    //get dx based on refinement level
    const auto dx = this->Geom(lev).CellSizeArray();

    //sets up particles to be iterated over, but doesn't do the actual iteration (inherits from AMReX ParIter, see BaseParticleContainer.hxx)
    for (GInX::ParticleIterator<StructType> pti(*this, lev); pti.isValid(); ++pti)
    {   
        const int np = pti.numParticles();

        //get the information related to the velocities and energy
        auto &attribs = pti.GetAttributes();
        CCTK_REAL *AMREX_RESTRICT ln_energy = attribs[StructType::ln_E].data();
        CCTK_REAL *AMREX_RESTRICT p_upt = attribs[StructType::p_upt].data(); //data will be overwritten
        CCTK_REAL *AMREX_RESTRICT deletion_reasons = attribs[StructType::deletion_reason].data();
        auto *AMREX_RESTRICT particles = &(pti.GetArrayOfStructs()[0]);

        //get the array of each grid array
        auto const lapse_array = lapse.array(pti);

        //needed for GPU
        auto self = this;

        //loop over all particles in current container
        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int i) noexcept
        {
            //get grid array index for interpolation based on particle position
            const long int i0 = get_interpolation_center(particles[i].pos(0), plo0[0], phi0[0], dx[0]);
            const long int j0 = get_interpolation_center(particles[i].pos(1), plo0[1], phi0[1], dx[1]);
            const long int k0 = get_interpolation_center(particles[i].pos(2), plo0[2], phi0[2], dx[2]);
            
            //interpolate grid array at particle position
            CCTK_REAL lapse_x;
            GInX::interpolate_array<5>(lapse_x, lapse_array, i0, j0, k0, particles[i].pos(0), particles[i].pos(1), particles[i].pos(2), dx, plo0);

            //calculate p^t and compare to max value
            p_upt[i] = exp(ln_energy[i]) / lapse_x; //stored for diagnostic purposes
            if (ln_energy[i] > log(max_energy * lapse_x)) //check if particle should be deleted (log used for better numerical accuracy despite recalculation)
            {
              particles[i].id() = -1;
              deletion_reasons[i] = DelReason::HORIZON;
            } 
        });
    }
}

template <typename StructType>
void RaytracingParticlesContainer<StructType>::calculate_kerr_conserved_quantities(
    const amrex::MultiFab &lapse,
    const amrex::MultiFab &shift,
    const amrex::MultiFab &metric,
    const int &lev)
{
    //get global grid bounds
    const auto plo0 = this->Geom(0).ProbLoArray(); //lower
    const auto phi0 = this->Geom(0).ProbHiArray(); //upper

    //get dx based on refinement level
    const auto dx = this->Geom(lev).CellSizeArray();

    //sets up particles to be iterated over, but doesn't do the actual iteration (inherits from AMReX ParIter, see BaseParticleContainer.hxx)
    for (GInX::ParticleIterator<StructType> pti(*this, lev); pti.isValid(); ++pti)
    {   
        const int np = pti.numParticles();

        //get the information related to the velocities and energy
        auto &attribs = pti.GetAttributes();
        CCTK_REAL *AMREX_RESTRICT ln_energy = attribs[StructType::ln_E].data();
        CCTK_REAL *AMREX_RESTRICT vels_x = attribs[StructType::vx].data();
        CCTK_REAL *AMREX_RESTRICT vels_y = attribs[StructType::vy].data();
        CCTK_REAL *AMREX_RESTRICT vels_z = attribs[StructType::vz].data();
        CCTK_REAL *AMREX_RESTRICT p_0 = attribs[StructType::U0].data();
        CCTK_REAL *AMREX_RESTRICT L_z = attribs[StructType::U1].data();
        CCTK_REAL *AMREX_RESTRICT V_sqr = attribs[StructType::U2].data();
        CCTK_REAL *AMREX_RESTRICT deletion_reasons = attribs[StructType::deletion_reason].data();
        auto *AMREX_RESTRICT particles = &(pti.GetArrayOfStructs()[0]);

        //get the array of each grid array
        auto const lapse_array = lapse.array(pti);
        auto const shift_array = shift.array(pti);
        auto const metric_array = metric.array(pti);

        //needed for GPU
        auto self = this;

        //loop over all particles in current container
        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int i) noexcept
        {   
            SKIP_DELETED_PARTICLES

            //get grid array index for interpolation based on particle position
            const long int i0 = get_interpolation_center(particles[i].pos(0), plo0[0], phi0[0], dx[0]);
            const long int j0 = get_interpolation_center(particles[i].pos(1), plo0[1], phi0[1], dx[1]);
            const long int k0 = get_interpolation_center(particles[i].pos(2), plo0[2], phi0[2], dx[2]);
            
            //interpolate grid array at particle position
            CCTK_REAL lapse_x;
            GInX::interpolate_array<5>(lapse_x, lapse_array, i0, j0, k0, particles[i].pos(0), particles[i].pos(1), particles[i].pos(2), dx, plo0);
            amrex::GpuArray<CCTK_REAL, 3> shift_x;
            GInX::interpolate_array<5>(shift_x, shift_array, i0, j0, k0, particles[i].pos(0), particles[i].pos(1), particles[i].pos(2), dx, plo0);
            amrex::GpuArray<CCTK_REAL, 6> gamma_x;
            GInX::interpolate_array<5>(gamma_x, metric_array, i0, j0, k0, particles[i].pos(0), particles[i].pos(1), particles[i].pos(2), dx, plo0);

            //calcuate conserved variables and store in junk U0, U1, U2 variables in particle data structure
            const CCTK_REAL E = exp(ln_energy[i]);
            p_0[i] = E * (lapse_x - (shift_x[0]*vels_x[i] + shift_x[1]*vels_y[i] + shift_x[2]*vels_z[i]));
            L_z[i] = E * (particles[i].pos(0)*vels_y[i] - particles[i].pos(1)*vels_x[i]);

            const CCTK_REAL inv_det_gamma = INV_DET_GAMMA(gamma_x);
            const amrex::GpuArray<CCTK_REAL, 6> gamma_inv_x = INV_GAMMA(gamma_x, inv_det_gamma);
            amrex::GpuArray<CCTK_REAL, 3> V_down = {vels_x[i], vels_y[i], vels_z[i]};
            
            V_sqr[i] = SPATIAL_INNER_PRODUCT(V_down, gamma_inv_x);
        });
    }
}

template <typename StructType>
void RaytracingParticlesContainer<StructType>::check_banned_zones(
    const int &level,
    const CCTK_INT4 &zones,
    const CCTK_REAL (&x)[10],
    const CCTK_REAL (&y)[10],
    const CCTK_REAL (&z)[10],
    const CCTK_REAL (&radius)[10],
    const CCTK_REAL (&a)[10])
{
    if (!zones)
    {
        return;
    }

    //sets up particles to be iterated over, but doesn't do the actual iteration (inherits from AMReX ParIter, see BaseParticleContainer.hxx)
    for (GInX::ParticleIterator<StructType> pti(*this, level); pti.isValid(); ++pti)
    {
        const int np = pti.numParticles();

        //get the information related to the velocities and energy
        auto &attribs = pti.GetAttributes();
        CCTK_REAL *AMREX_RESTRICT deletion_reasons = attribs[StructType::deletion_reason].data(); // RaytracingX: Add deletion reason.
        auto *AMREX_RESTRICT particles = &(pti.GetArrayOfStructs()[0]);

        //needed for GPU
        auto self = this;

        //loop over all particles in current container
        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int i) noexcept
        {
            //loop over each specified banned zone
            for (int check = 0; check < zones; check++)
            {
                //check to make sure specified spin and radius/mass are valid
                if (radius[check] < a[check] * 2)
                {
                  CCTK_VERROR("Banned zone %i exceeds its maximum spin", check);
                }

                //calculate distance between particle and banned zone
                const CCTK_REAL dx = particles[i].pos(0) - x[check];
                const CCTK_REAL dy = particles[i].pos(1) - y[check];
                const CCTK_REAL dz = particles[i].pos(2) - z[check];

                //see RaytracingContainer.hxx for equations written out
                const CCTK_REAL R2minusa2 = dx*dx + dy*dy + dz*dz - a[check]*a[check];
                const CCTK_REAL r = sqrt((R2minusa2 + sqrt(R2minusa2*R2minusa2+4*a[check]*a[check]*z[check]*z[check])) / 2);

                if (!(r > 0)) { CCTK_ERROR("Issue with calculating distance to banned zone."); }

                //if particle within Kerr BH (in Kerr-Schild) horizon, delete particle
                if (r <= (radius[check] + sqrt(radius[check]*radius[check]-4*a[check]*a[check])) / 2.0)
                {
                  particles[i].id() = -1;
                  deletion_reasons[i] = -check - DelReason::BANNED_REGION_OFFSET; //specifies which banned zone the particle interacted with
                }
            }
        });
    }
}

template <typename StructType>
void RaytracingParticlesContainer<StructType>::normalize_velocity(
    const amrex::MultiFab &metric,
    const int level)
{
    //get global grid bounds
    const auto plo0 = this->Geom(0).ProbLoArray(); //lower
    const auto phi0 = this->Geom(0).ProbHiArray(); //upper

    //get dx based on refinement level
    const auto dx = this->Geom(lev).CellSizeArray();

    const CCTK_REAL m = this->mass;

    //sets up particles to be iterated over, but doesn't do the actual iteration (inherits from AMReX ParIter, see BaseParticleContainer.hxx)
    for (GInX::ParticleIterator<StructType> pti(*this, lev); pti.isValid(); ++pti)
    {   
        const int np = pti.numParticles();

        //get the information related to the velocities and energy
        auto &attribs = pti.GetAttributes();
        CCTK_REAL *AMREX_RESTRICT vels_x = attribs[StructType::vx].data();
        CCTK_REAL *AMREX_RESTRICT vels_y = attribs[StructType::vy].data();
        CCTK_REAL *AMREX_RESTRICT vels_z = attribs[StructType::vz].data();
        auto *AMREX_RESTRICT particles = &(pti.GetArrayOfStructs()[0]);

        //get the array of each grid array
        auto const lapse_array = lapse.array(pti);
        auto const shift_array = shift.array(pti);
        auto const metric_array = metric.array(pti);

        //needed for GPU
        auto self = this;

        //loop over all particles in current container
        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int i) noexcept
        {   
            //get grid array index for interpolation based on particle position
            const long int i0 = get_interpolation_center(particles[i].pos(0), plo0[0], phi0[0], dx[0]);
            const long int j0 = get_interpolation_center(particles[i].pos(1), plo0[1], phi0[1], dx[1]);
            const long int k0 = get_interpolation_center(particles[i].pos(2), plo0[2], phi0[2], dx[2]);

            //interpolate grid array at particle position
            amrex::GpuArray<CCTK_REAL, 6> gamma_x;
            GInX::interpolate_array<5>(gamma_x, metric_array, i0, j0, k0, particles[i].pos(0), particles[i].pos(1), particles[i].pos(2), dx, plo0);

            const CCTK_REAL inv_det_gamma = INV_DET_GAMMA(gamma_x);
            const amrex::GpuArray<CCTK_REAL, 6> gamma_inv_x = INV_GAMMA(gamma_x, inv_det_gamma);
            
            //normalize velocity
            const CCTK_REAL v_down[3] = {vels_x[i], vels_y[i], vels_z[i]};
            const CCTK_REAL v_squared = SPATIAL_INNER_PRODUCT(v_down, gamma_inv_x);
            
            const CCTK_REAL v = std::sqrt(v_squared);
            const CCTK_REAL alpha = std::sqrt(1. - m * m / (E * E));

            vels_x[i] = v_down[0] * alpha / v;
            vels_y[i] = v_down[1] * alpha / v;
            vels_z[i] = v_down[2] * alpha / v; 
        });
    }
}