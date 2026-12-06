/******************************************************************************\
*  sampler.h                                                                   *
*                                                                              *
*  Implements different random points samplers using a curve query class.      *
*  All points must be in the interior of the curve.                            *
*                                                                              *
*              Written by A.N.                                  11-23-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include "geom.h"
#include "curve.h"
#include "surface.h"

PointCloudType poissonDiskSampling( const Curve2DQueriesClass &query, RealType r, std::size_t k );
PointCloudType uniformSampling( const Curve2DQueriesClass &query, std::size_t gridSize );
// PointCloudType quadTreeSampling( const Curve2DQueriesClass &query,
//                                  const SurfaceClass &surface,
//                                  std::size_t rowPerNode, 
//                                  std::size_t colPerNode );
