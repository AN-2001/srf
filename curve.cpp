#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>
#include <cmath>

static inline bool isInside( const Polyline2DType &boundary, const Point2DType &p, bool inside = false );

Polyline2DType projectCurve( const Polyline3DType &curve )
{
    Polyline2DType res;
    for ( const auto &p : curve ) 
        res.emplace_back( p.x, p.y );
    return res;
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

bool Curve2DQueriesClass::isInside( const Point2DType &p ) const
{
    bool inside = false;
    for ( const auto &b : projections )
        inside = ::isInside( b, p, inside );
    return inside;
}

static inline bool isInside(
    const Polyline2DType &boundary,
    const Point2DType &p,
    bool inside )
{
    const std::size_t n = boundary.size();
    if ( n < 3 )
        return false;

    constexpr RealType tolerance = 1e-12;

    for ( std::size_t i = 0, j = n - 1; i < n; j = i++ ) {
        const auto &a = boundary[j];
        const auto &b = boundary[i];

        const RealType dx = b.x - a.x;
        const RealType dy = b.y - a.y;

        const RealType lengthSq = dx * dx + dy * dy;

        // Point-on-segment test.
        if ( lengthSq > 0 ) {
            const RealType t = std::clamp(
                ((p.x - a.x) * dx + (p.y - a.y) * dy) / lengthSq,
                RealType(0), RealType(1)
            );

            const RealType closestX = a.x + t * dx;
            const RealType closestY = a.y + t * dy;

            const RealType distSq =
                (p.x - closestX) * (p.x - closestX) +
                (p.y - closestY) * (p.y - closestY);

            if ( distSq <= tolerance * tolerance )
                return true;
        }

        // Ray-casting test.
        if ( (a.y > p.y) != (b.y > p.y) ) {
            const RealType xIntersect =
                a.x + (p.y - a.y) * dx / dy;

            if ( p.x < xIntersect )
                inside = !inside;
        }
    }

    return inside;
}

bool Curve2DQueriesClass::AABB2DIntersection( const AABB2DType &AABB ) const
{
    for ( const auto &c : projections )
    {
        std::size_t i, j;
        i = 0;
        j = c.size() - 1;
        for ( ; i < c.size(); j = i++ )
            if ( AABB2DLineSegmentIntersection( AABB, c[ j ], c[ i ] ) )
                    return true;
    }
    return false;
}
