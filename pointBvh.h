/******************************************************************************\
*  pointBvh.h                                                                  *
*                                                                              *
*  point Bounding volume hierarchy implementation.                             *
*  This file implements a BVH for quickly querying points.                     *
*                                                                              *
*              Written by A.N.                                  12-05-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "geom.h"
#include <span>
#include <vector>
#include "bvhDefs.h"
#include "quadratureUnits.h"

class PointBVH 
{
    private:
        std::vector< BVHNode > nodes;
        std::vector< BVHLeaf > leaves;
        std::span< QuadraturePointStruct > points;
        std::vector< int > topology;

        void queryAux( const CircleType &c1,
                       const CircleType &c2,
                       int node,
                       std::vector< int > &ret ) const;
    public:
        PointBVH( std::span< QuadraturePointStruct > points );
        std::vector< int > query( const CircleType &c1, const CircleType &c2 ) const;
        const std::vector< int > &getAll() const
        {
            return topology;
        }
};
