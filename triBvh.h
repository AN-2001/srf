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
#include "bvhDefs.h"

class TriangleBVH 
{
    private:
        std::vector< BVHNode > nodes;
        std::vector< BVHLeaf > leaves;
        std::span< AABB2DType > AABBs;
        std::span< Point2DType > centroids;
        std::vector< int > topology;

        void queryAux( const CircleType &c1,
                       const CircleType &c2,
                       int node,
                       std::vector< int > &ret ) const;
    public:
        TriangleBVH( std::span< AABB2DType > AABBs,
                     std::span< Point2DType > centroids );

        /* Looks up relevant elements in the union of c1 and c2, this is all we need for this project. */
        /* The check is done using the boolean or :)                                                   */
        std::vector< int > query( const CircleType &c1, const CircleType &c2 ) const;

        const std::vector< int > &getAll() const
        {
            return topology;
        }
};
