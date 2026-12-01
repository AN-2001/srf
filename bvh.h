/******************************************************************************\
*  bvh.h                                                                       *
*                                                                              *
*  Bounding volume hierarchy implementation.                                   *
*  This file implements a boundary volume hierarchy for planar triangle meshes.*
*  Its goal is to accelerate triangle quadrature integration.                  *
*                                                                              *
*              Written by A.N.                                  11-30-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include "geom.h"
#include "mesh.h"
#include <vector>

using QuadraturePoint = Point3DType;

struct IntegrationTriangleStruct {
    AABB2DType AABB;
    Point2DType centroid;
    RealType area;
    std::vector< QuadraturePoint > quadraturePoints;
};

using TriangleVectorIter = std::vector< IntegrationTriangleStruct >::iterator;

struct BVHNode {
    AABB2DType AABB;
    TriangleVectorIter first, last; /* iterate in range [first, last) */
    int left, right; /* Indices of left and right children. */
    bool isLeaf;
};

class TriangleBVH 
{
    private:
        std::vector< IntegrationTriangleStruct > triangles;
        std::vector< BVHNode > nodes;

        void queryAux( const AABB2DType &domain, int node, std::vector< IntegrationTriangleStruct > &ret ) const;
    public:
        TriangleBVH( const MeshStruct &mesh );
        std::vector< IntegrationTriangleStruct > query( const AABB2DType &domain ) const;
        const std::vector< IntegrationTriangleStruct > &getAll() const
        {
            return triangles;
        }
};
