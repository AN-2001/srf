/******************************************************************************\
*  curve.h                                                                     *
*                                                                              *
*  Handles functions related to curves, curves are represented as polylines.   *
*  This file handles both 2D and 3D polylines, it includes functiosn for       *
*  transforming them, moving between them, and calculating AABBs.              *
*                                                                              *
*              Written by A.N.                                  11-12-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include <vector>
#include "defs.h"
#include "geom.h"

/* Curves come in as polylines. */
using Polyline2DType = std::vector< Point2DType >;
using Polyline3DType = std::vector< Point3DType >;

/* Projects a 3D curve to a 2D one by discarding the Z component. */
Polyline2DType projectCurve( const Polyline3DType &curve );

/* Subdivides a curve so that the planar( x-y ) distance between any two adjascent vertices */
/* is less or equal to maxDist. */
Polyline3DType subdivideCurveUsingPlanarDist( const Polyline3DType &curve, RealType maxDist );

/* Computes the AABB of a 2D curve. */
AABB2DType computeAABB( const Polyline2DType &polyline );

AABB2DType computeAABB( const std::vector< Polyline2DType > &polyline );
