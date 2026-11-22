#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <cmath>

Polyline2DType projectCurve( const Polyline3DType &curve )
{
    Polyline2DType res;
    for ( const auto &p : curve ) 
        res.emplace_back( p.x, p.y );
    return res;
}

Polyline3DType subdivideCurveUsingPlanarDist( const Polyline3DType &curve, RealType maxDist )
{
    Polyline3DType ret;
    std::size_t prev = curve.size() - 1;
    std::size_t curr = 0;
    for ( ; curr < curve.size(); prev = curr++ ) {
        const auto &vPrev = curve[ prev ];
        const auto &vCurr = curve[ curr ];

        const auto &diff = vPrev - vCurr;
        RealType len = std::sqrt( diff.x * diff.x + diff.y * diff.y );
        unsigned divisions = std::floor( len / maxDist );

        ret.push_back( vPrev );
        for ( std::size_t i = 1; i < divisions; ++i ) {
            RealType t = RealType( i ) / divisions;
            ret.push_back( vPrev * ( 1 - t ) + vCurr * t );
        }
    }

    return ret;
}

AABB2DType computeAABB( const Polyline2DType &polyline )
{
    AABB2DType ret{ { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } };
    for ( const auto &p : polyline ) {
        ret[ 0 ].x = std::min( p.x, ret[ 0 ].x );
        ret[ 0 ].y = std::min( p.y, ret[ 0 ].y );

        ret[ 1 ].x = std::max( p.x, ret[ 1 ].x );
        ret[ 1 ].y = std::max( p.y, ret[ 1 ].y );
    }

    return ret;
}

AABB2DType computeAABB( const std::vector< Polyline2DType > &polyline )
{
    AABB2DType ret{ { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } };
    for ( const auto &c : polyline ) {
        AABB2DType tmp = computeAABB( c );

        ret[ 0 ].x = std::min( ret[ 0 ].x, tmp[ 0 ].x );
        ret[ 0 ].y = std::min( ret[ 0 ].y, tmp[ 0 ].y );

        ret[ 1 ].x = std::max( ret[ 1 ].x, tmp[ 1 ].x );
        ret[ 1 ].y = std::max( ret[ 1 ].y, tmp[ 1 ].y );
    }

    return ret;
}
