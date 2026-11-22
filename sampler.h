#pragma once

#include "defs.h"
#include "geom.h"
#include "curve.h"
#include <mdspan>

using PointCloudType = std::vector< Point2DType >;
PointCloudType poissonDiskSampling( const std::vector< Polyline2DType > &boundary, RealType r, std::size_t k );

std::vector< RealType > computeDistanceGrid( const std::vector< Polyline2DType >  &boundary,
                                             const AABB2DType &AABB,
                                             RealType r );
RealType approxDistToBoundary( const  std::mdspan< RealType, std::dextents< std::size_t, 2 > > distGrid, RealType gridSize, const Point2DType &point );
