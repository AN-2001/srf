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
#include "random.h"

/* Curves come in as polylines. */
using Polyline2DType = std::vector< Point2DType >;
using Polyline3DType = std::vector< Point3DType >;

/* Projects a 3D curve to a 2D one by discarding the Z component. */
Polyline2DType projectCurve( const Polyline3DType &curve );

/* Computes the AABB of a 2D curve. */
AABB2DType computeAABB( const Polyline2DType &polyline );
AABB2DType computeAABB( const std::vector< Polyline2DType > &polyline );

/* Forward decleration. */
class QuadTree;

class Curve2DQueriesClass {
    private:
        std::vector< Polyline3DType > curves;
        std::vector< Polyline2DType > projections;

    public:
        AABB2DType AABB;
        Curve2DQueriesClass() = default;

        Curve2DQueriesClass( const std::vector< Polyline3DType > &curves ) :
            curves( curves )
        {
            for ( const auto &c : curves )
                projections.push_back( projectCurve( c ) );
            AABB = computeAABB( projections );
        }

        Curve2DQueriesClass( const Curve2DQueriesClass &other ) = default;
        Curve2DQueriesClass &operator=( const Curve2DQueriesClass &other ) = default;
        Curve2DQueriesClass( Curve2DQueriesClass &&other ) = default;
        Curve2DQueriesClass &operator=( Curve2DQueriesClass &&other ) = default;
        ~Curve2DQueriesClass() = default;

        [[nodiscard]] bool isInside( const Point2DType &p ) const;

        [[nodiscard]] bool AABB2DIntersection( const AABB2DType &AABB ) const;
        [[nodiscard]] Point3DType sampleCurve( std::size_t id, std::size_t indx ) const 
        {
            return curves[ id ][ indx ];
        }

        [[nodiscard]] std::vector< Polyline2DType > &getProjections()
        {
            return projections;
        }

        /* Kinda janky, but the sampler needs a lot of this data and it's kinda internal. */
        friend PointCloudType poissonDiskSampling( RNGClass &rng,
                                            const Curve2DQueriesClass &query,
                                            RealType r,
                                            std::size_t k );
        friend PointCloudType uniformSampling( const Curve2DQueriesClass &query,
                                               std::size_t gridSize );

        friend PointCloudType quadTreeSampling( const Curve2DQueriesClass &query,
                                         const QuadTree &quadTree,
                                         std::size_t rowPerNode, 
                                         std::size_t colPerNode );
};
