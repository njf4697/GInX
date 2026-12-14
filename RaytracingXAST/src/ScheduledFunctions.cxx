/**
 * \file ScheduledFunctions.cxx
 * \brief Contains the scheduled functions that are scheduled by RaytracingXAST
 *
 * This file contains the scheduled functions from RaytracingXAST that enable non-fast light,
 * analytic metric images for RaytracingX. These use methods exposed from AnalyticalSpacetimeX
 */

#include "RaytracingContainer.hxx"
#include "AST_Spacetime.hxx"

//debugging macros
#ifndef VERBOSE
#define VERBOSE(str) if (verbose) { CCTK_VINFO("%s", str); }
#endif

/**
 * \brief Check parameteters for RaytracingXAST
 * 
 * Ensures that parameters passed in from the parameter file are valid for RaytracingX. These are all inhereted from AnalyticalSpacetimeX,
 * and are set to 0 so AnalyticalSpacetimeX does not run and RaytracingXAST takes over the scheduling of analytical spacetime reading:
 * @li \ref move_every.
 * @li \ref resize_every (not supported by RaytracingXAST).
 * @li \ref evolve_metric_every.
 * 
 * \see move_every
 * \see resize_every
 * \see evolve_metric_every
 */
extern "C" void CheckParametersRXAST(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  VERBOSE("CheckParametersRXAST")

  if (move_every != 0) {
    CCTK_ERROR("RaytracingXAST requires AnalyticalSpacetimeX::move_every to be zero. If fast_light is false, RaytracingX uses its own move_every=1");
  }
  if (resize_every != 0) {
    CCTK_ERROR("RaytracingXAST requires AnalyticalSpacetimeX::resize_every to be zero as it does not support it");
  }
  if (evolve_metric_every != 0) {
    CCTK_ERROR("RaytracingXAST requires AnalyticalSpacetimeX::evolve_metric_every to be zero. If fast_light is false, RaytracingX uses its own evolve_metric_every=1");
  }
}

/**
 * \brief Sets the initial time for Raytracing with the initial time set in the parameter file
 * 
 * Sets the initial time for Raytracing with the initial time set in the parameter file. Scheduled
 * before RaytracingX reads it.
 */
extern "C" void SetRaytracingInitialTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  VERBOSE("SetRaytracingInitialTime")

  *RX_t0 += AST_t0;
}

/**
 * \brief Sets the metric to the value in \ref RX_time
 * 
 * Sets the metric to the value in \ref RX_time. A wrapper for
 * \ref SetMetric from AnalyticalSpacetimeX.
 * 
 * \see SetMetric
 */
extern "C" void RaytracingXAST_SetMetric(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_PARAMETERS;
  DECLARE_CCTK_ARGUMENTS;

  VERBOSE("RaytracingXAST_SetMetric")

  //ensure it only happends during initialization if fast_light is true
  if (cctk_iteration > 0 && fast_light) { return; }
  //if (num_photons == 0) { return; } is missing so it still runs during regridding

  AnalyticalSpacetimeX::SetMetric(CCTK_PASS_CTOC, *RX_time);
}

/**
 * \brief Sets the metric to the value in \ref RX_time plus half \ref RX_dt
 * 
 * Sets the metric to the value in \ref RX_time. A wrapper for
 * \ref SetMetric from AnalyticalSpacetimeX.
 * 
 * \see SetMetric
 */
extern "C" void RaytracingXAST_SetMetricPlusHalfDeltaTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_PARAMETERS;
  DECLARE_CCTK_ARGUMENTS;

  VERBOSE("RaytracingXAST_SetMetricPlusHalfDeltaTime")

  if (num_photons == 0) { return; }

  AnalyticalSpacetimeX::SetMetric(CCTK_PASS_CTOC, *RX_time + 0.5* *RX_dt);
}

/**
 * \brief Sets the metric to the value in \ref RX_time plus \ref RX_dt
 * 
 * Sets the metric to the value in \ref RX_time. A wrapper for
 * \ref SetMetric from AnalyticalSpacetimeX.
 * 
 * \see SetMetric
 */
extern "C" void RaytracingXAST_SetMetricPlusDeltaTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  VERBOSE("RaytracingXAST_SetMetricPlusDeltaTime")

  if (num_photons == 0) { return; }

  AnalyticalSpacetimeX::SetMetric(CCTK_PASS_CTOC, *RX_time + *RX_dt);
}

/**
 * \brief Sets the black hole positions to the value in \ref RX_time 
 * 
 * Sets the values stored in AnalyticalSpacetimeX::BH_PN_Trajectories to
 * those read in from the trajectory file. A wrapper for
 * \ref SetPositions from AnalyticalSpacetimeX.
 * 
 * \see SetPositions
 */
extern "C" void RaytracingXAST_SetPositions(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  VERBOSE("RaytracingXAST_SetPositions")

  //ensure it only happends during initialization if fast_light is true
  if (cctk_iteration > 0 && fast_light) { return; }

  AnalyticalSpacetimeX::SetPositions(CCTK_PASS_CTOC, *RX_time);
}

/**
 * \brief Sets the center of the refinement levels to the black holes
 * 
 * Sets the center of the refinement levels stored in BoxInBox::position_i[0-1]
 * for i in x, y, and z, to the values stored in AnalyticalSpacetimeX::BH_PN_Trajectories.
 * A wrapper for \ref MoveGrids from AnalyticalSpacetimeX.
 * 
 * <b> This does not move the grids, that is done through CarpetX. Ensure 
 * CarpetX::regrid_every>0 to move the grid.</b>
 * 
 * \see MoveGrids
 */
extern "C" void RaytracingXAST_MoveGrids(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  VERBOSE("RaytracingXAST_MoveGrids")

  //ensure it only happends during initialization if fast_light is true
  if (cctk_iteration > 0 && fast_light) { return; }

  AnalyticalSpacetimeX::MoveGrids::MoveGrids(CCTK_PASS_CTOC);
}