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

#include <cmath>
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

class Curve2DQueriesClass {
    private:
        std::vector< Polyline3DType > originalCurves;
        std::vector< Polyline2DType > originalProjections;
        std::vector< Polyline3DType > subdividedCurves;
        std::vector< Polyline2DType > subdividedProjections;
        RealType gridSize;
        std::size_t gridWidth;
        std::size_t gridHeight;
        std::vector< RealType > distGrid;
        std::vector< RealType > heightGrid;
        std::vector< Vector2DType > distGradGrid;
        std::vector< Vector2DType > heightGradGrid;

        RealType bilinearInterpolation( const std::vector< RealType > &grid, const Point2DType &p ) const;
        Vector2DType bilinearInterpolation2D( const std::vector< Vector2DType > &grid, const Point2DType &p ) const;

        void buildDistGrid();
        void buildHeightGrid();
        void buildDistGradGrid();
        void buildHeightGradGrid();

    public:
        AABB2DType AABB;
        Curve2DQueriesClass() = default;

        Curve2DQueriesClass( const std::vector< Polyline3DType > &curves, RealType gridSize, RealType maxSubdivisionDist ) :
            originalCurves( curves ),
            gridSize( gridSize )
        {
            for ( const auto &c : originalCurves ) {
                subdividedCurves.push_back( subdivideCurveUsingPlanarDist( c, maxSubdivisionDist ) );
                originalProjections.push_back( projectCurve( c ) );
            }

            for ( const auto &c : subdividedCurves )
                subdividedProjections.push_back( projectCurve( c ) );

            AABB = computeAABB( originalProjections );
            gridWidth = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].x - AABB[ 0 ].x ) / gridSize ) + 1 );
            gridHeight = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].y - AABB[ 0 ].y ) / gridSize ) + 1 );
            buildDistGrid();
            buildHeightGrid();
            buildDistGradGrid();
            buildHeightGradGrid();
        }

        Curve2DQueriesClass( const Curve2DQueriesClass &other ) = default;
        Curve2DQueriesClass &operator=( const Curve2DQueriesClass &other ) = default;
        Curve2DQueriesClass( Curve2DQueriesClass &&other ) = default;
        Curve2DQueriesClass &operator=( Curve2DQueriesClass &&other ) = default;
        ~Curve2DQueriesClass() = default;

        [[nodiscard]] bool isInside( const Point2DType &p ) const;

        /* Both approximations use bilinear interpolation, might use bicubic in the future. */
        [[nodiscard]] RealType approxDistToBoundary( const Point2DType &p ) const;
        [[nodiscard]] RealType approxHeightOnClosestBoundary( const Point2DType &p ) const;
        [[nodiscard]] Vector2DType approxDistToBoundaryGradient( const Point2DType &p ) const;
        [[nodiscard]] Vector2DType approxHeightOnClosestBoundaryGradient( const Point2DType &p ) const;
        [[nodiscard]] bool AABB2DIntersection( const AABB2DType &AABB ) const;
        [[nodiscard]] Point3DType sampleCurve( std::size_t id, std::size_t indx ) const 
        {
            return subdividedCurves[ id ][ indx ];
        }

        [[nodiscard]] std::vector< Polyline2DType > &getProjections()
        {
            return subdividedProjections;
        }

        /* Kinda janky, but the sampler needs a lot of this data and it's kinda internal. */
        friend PointCloudType poissonDiskSampling( const Curve2DQueriesClass &query,
                                            RealType r,
                                            std::size_t k );
        friend PointCloudType uniformSampling( const Curve2DQueriesClass &query,
                                               std::size_t gridSize );
};
