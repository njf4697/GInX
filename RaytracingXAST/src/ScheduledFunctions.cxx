/**
 * \file ScheduledFunctions.cxx
 * \brief Contains the scheduled functions that are scheduled by RaytracingXAST
 *
 * This file contains the scheduled functions from RaytracingXAST that enable non-fast light,
 * analytic metric images for RaytracingX. These use methods exposed from AnalyticalSpacetimeX
 */

#include "RaytracingContainer.hxx"
#include "AST_Spacetime_SetMetric.hxx"

//debugging macros
#define VERBOSE_START(str) if (verbose) { CCTK_VINFO("start method: %s", str); }
#define VERBOSE_END(str) if (verbose) { CCTK_VINFO("start method: %s", str); }
#define VVERBOSE_START(str) if (very_verbose) { CCTK_VINFO("start method: %s", str); }
#define VVERBOSE_END(str) if (very_verbose) { CCTK_VINFO("end method: %s", str); }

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
 * \br
 */
extern "C" void SetRaytracingInitialTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  *RX_t0 += AST_t0;
}

extern "C" void SetMetric(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_PARAMETERS;
  DECLARE_CCTK_ARGUMENTS;

  if (cctk_iteration > 0 && fast_light) { return; }

  AnalyticalSpacetimeX::SetMetricHelper(CCTK_PASS_CTOC, *RX_time);
}

extern "C" void SetMetricPlusHalfDeltaTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_PARAMETERS;
  DECLARE_CCTK_ARGUMENTS;

  if (num_photons == 0) { return; }
  if (cctk_iteration > 0 && fast_light) { return; }

  AnalyticalSpacetimeX::SetMetricHelper(CCTK_PASS_CTOC, *RX_time + 0.5* *RX_dt);
}

extern "C" void SetMetricPlusDeltaTime(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (num_photons == 0) { return; }
  if (cctk_iteration > 0 && fast_light) { return; }
  
  AnalyticalSpacetimeX::SetMetricHelper(CCTK_PASS_CTOC, *RX_time + *RX_dt);
}

extern "C" void SetPositions(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (cctk_iteration > 0 && fast_light) { return; }

  AnalyticalSpacetimeX::SetPositionsHelper(CCTK_PASS_CTOC, *RX_time);
}

extern "C" void MoveGrids(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (cctk_iteration > 0 && fast_light) { return; }

  MoveGridsHelper(CCTK_PASS_CTOC);
}