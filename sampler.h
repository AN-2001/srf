#pragma once

#include "defs.h"
#include "geom.h"
#include "curve.h"

PointCloudType poissonDiskSampling( const Curve2DQueriesClass &query, RealType r, std::size_t k );
