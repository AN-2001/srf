/******************************************************************************\
*  mesh.h                                                                      *
*                                                                              *
*  Includes definition for a mesh(for our purposes).                           *
*  Includes functionality for building a mesh from a pointcloud.               *
*  This is done via the Triangle library ( by Shewchuck et al ) using constra- *
*  ined Delaunay Triangulation.                                                *
*                                                                              *
*              Written by A.N.                                  11-12-2026     *
*                                                                              *
\******************************************************************************/

#pragma once
#include "curve.h"
#include "geom.h"
#include <array>
#include <functional>

struct MeshStruct {
    std::vector< Point3DType > vertices; /* List of vertices. */
    std::size_t boundaryCutoff; /* everything < than this is on the boundary. */
    std::vector< std::array< std::size_t, 3 > > triangles; /* List of triangles, each triangle is 3 indices to 3 vertices ccw. */
    std::vector< std::array< std::size_t, 2 > > boundary; /* List of boundary edges, each edge is 2 indices to 2 vertices. */
};

/* Builds a mesh from a given boundary and point cloud.                          */
/* Also receives an optional list of hole boundaries and points in holes.        */
/* If holes are provided the triangulation will take them into account.          */
/* Also takes a "zAssigner" callback as input, this callback is responsible for  */
/* setting the Z-value along the boundary and the whole curves. It takes a curve */
/* id + idx as input. Curve Id 0 corresponds to the boudnary and starting from 1 */
/* it corresonds to holes.                                                       */
/* Idx corresponds to the point at index Idx in the curresponding curve.         */
/* The mesh is built using Delaunay triangulation using the Triangle library.    */
MeshStruct meshBuild( const Polyline2DType &boundary,
                      const PointCloudType &pointCloud,
                      std::function< RealType( int, int ) > zAssigner,
                      const std::vector< Polyline2DType > &holes = {},
                      const std::vector< Point2DType > &pointsInHoles = {} );

/* Computes the AABB of a mesh, it does so by looking at every triangle.         */
AABB3DType computeAABB( const MeshStruct &mesh );

/* Transforms a mesh. */
MeshStruct operator*( const MatType &mat, const MeshStruct &surface );

