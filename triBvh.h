/******************************************************************************\
*  triBvh.h                                                                    *
*                                                                              *
*  Triangle Bounding volume hierarchy implementation.                          *
*  This file impelemnts a BVH to quickly query quadrature units during integr- *
*  ation.                                                                      *
*                                                                              *
*              Written by A.N.                                  11-30-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "geom.h"
#include <span>
#include <vector>

struct BVHNode {
    AABB2DType AABB;
    int left, right, leafIndex; /* Indices of left and right children + leafIndex if it's a leaf */
};

struct BVHLeaf {
    std::vector< int >::iterator start, end;
};

class TriangleBVH 
{
    private:
        std::vector< BVHNode > nodes;
        std::vector< BVHLeaf > leaves;
        std::span< AABB2DType > AABBs;
        std::span< Point2DType > centroids;
        std::vector< int > topology;

        void queryAux( const AABB2DType &domain, int node, std::vector< int > &ret ) const;
    public:
        TriangleBVH( std::span< AABB2DType > AABBs,
                     std::span< Point2DType > centroids );
        std::vector< int > query( const AABB2DType &domain ) const;
        const std::vector< int > &getAll() const
        {
            return topology;
        }
};
