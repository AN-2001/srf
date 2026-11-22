/******************************************************************************\
*  surface.h                                                                   *
*                                                                              *
*  Includes definition for a surface(for our purposes).                        *
*  Includes functionality to build a planar surface from provided boundaries   *
*  and a point-cloud. And includes a converter from surfaces to a polygon list.*
*                                                                              *
*              Written by A.N.                                  11-12-2026     *
*                                                                              *
\******************************************************************************/

#pragma once
#include "curve.h"
#include "geom.h"
#include "sampler.h"
#include <array>
#include <functional>

struct SurfaceStruct {
    std::vector< Point3DType > vertices; /* List of vertices. */
    std::size_t boundaryCutoff; /* everything < than this is on the boundary. */
    std::vector< std::array< std::size_t, 3 > > triangles; /* List of triangles, each triangle is 3 indices to 3 vertices ccw. */
    std::vector< std::vector< std::size_t > > vertexMap; /* maps a single vertex to its incident triangles. */
};

/* Builds a surface from a given boundary and point cloud.                       */
/* Also receives an optional list of hole boundaries and points in holes.        */
/* If holes are provided the triangulation will take them into account.          */
/* Also takes a "zAssigner" callback as input, this callback is responsible for  */
/* setting the Z-value along the boundary and the whole curves. It takes a curve */
/* id + idx as input. Curve Id 0 corresponds to the boudnary and starting from 1 */
/* it corresonds to holes.                                                       */
/* Idx corresponds to the point at index Idx in the curresponding curve.         */
/* The surface is built using Delaunay triangulation using the Triangle library. */
SurfaceStruct buildSurface( const Polyline2DType &boundary,
                            const PointCloudType &pointCloud,
                            std::function< RealType( int, int ) > zAssigner,
                            const std::vector< Polyline2DType > &holes = {},
                            const std::vector< Point2DType > &pointsInHoles = {} );

/* Computes the AABB of a surface, it does so by looking at every triangle. */
AABB3DType computeAABB( const SurfaceStruct &surface );

/* Transforms a surface. */
SurfaceStruct operator*( const MatType &mat, const SurfaceStruct &surface );
