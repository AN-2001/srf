#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>
#include <cmath>
#include <mdspan>

static inline bool isInside( const Polyline2DType &boundary, const Point2DType &p, bool inside = false );
static inline RealType exactDistToBoundary( const std::vector< Polyline2DType > &curves, Point2DType p );
static inline RealType exactClosesetHeightOnBoundary( const std::vector< Polyline3DType > &curves, Point2DType p );
static inline Vector2DType exactDistToBoundaryGradient( const std::vector< Polyline2DType > &curves,
                                                        Point2DType p );
static inline Vector2DType exactClosestHeightOnBoundaryGradient( const std::vector< Polyline3DType > &curves,
                                                                 Point2DType p );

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
            Vector3DType diff = vCurr - vPrev;
            ret.push_back( vPrev + diff * t );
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

void Curve2DQueriesClass::buildDistGrid()
{
    const std::size_t gridWidth = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].x - AABB[ 0 ].x ) / gridSize ) + 1 );
    const std::size_t gridHeight = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].y - AABB[ 0 ].y ) / gridSize ) + 1 );
    this -> distGrid = std::vector< RealType >( gridHeight * gridWidth );
    std::mdspan gridView( this -> distGrid.data(), gridHeight, gridWidth );
    for ( std::size_t i = 0; i < gridHeight; i++ ) {
        for ( std::size_t j = 0; j < gridWidth; j++ ) {
            Point2DType p = AABB[ 0 ] + Vector2DType{ j * gridSize,  i * gridSize };
            gridView[ i, j ] = exactDistToBoundary( subdividedProjections, p );
        }
    }
}

void Curve2DQueriesClass::buildHeightGrid()
{
    this -> heightGrid = std::vector< RealType >( gridHeight * gridWidth );
    std::mdspan heightGridView( this -> heightGrid.data(), gridHeight, gridWidth );
    for ( std::size_t i = 0; i < gridHeight; i++ ) {
        for ( std::size_t j = 0; j < gridWidth; j++ ) {
            Point2DType p = AABB[ 0 ] + Vector2DType{ j * gridSize,  i * gridSize };
            heightGridView[ i, j ] = exactClosesetHeightOnBoundary( subdividedCurves, p );
        }
    }
}

void Curve2DQueriesClass::buildDistGradGrid()
{
    this -> distGradGrid = std::vector< Vector2DType >( gridHeight * gridWidth );
    std::mdspan distGradGridView( this -> distGradGrid.data(), gridHeight, gridWidth );
    for ( std::size_t i = 0; i < gridHeight; i++ ) {
        for ( std::size_t j = 0; j < gridWidth; j++ ) {
            Point2DType p = AABB[ 0 ] + Vector2DType{ j * gridSize,  i * gridSize };
            distGradGridView[ i, j ] = exactDistToBoundaryGradient( subdividedProjections, p );
        }
    }

}

void Curve2DQueriesClass::buildHeightGradGrid()
{
    this -> heightGradGrid = std::vector< Vector2DType >( gridHeight * gridWidth );
    std::mdspan distGradGridView( this -> heightGradGrid.data(), gridHeight, gridWidth );
    for ( std::size_t i = 0; i < gridHeight; i++ ) {
        for ( std::size_t j = 0; j < gridWidth; j++ ) {
            Point2DType p = AABB[ 0 ] + Vector2DType{ j * gridSize,  i * gridSize };
            distGradGridView[ i, j ] = exactClosestHeightOnBoundaryGradient( subdividedCurves, p );
        }
    }

}

bool Curve2DQueriesClass::isInside( const Point2DType &p ) const
{
    bool inside = false;
    for ( const auto &b : originalProjections )
        inside = ::isInside( b, p, inside );
    return inside;
}

RealType Curve2DQueriesClass::bilinearInterpolation( const std::vector< RealType > &grid, const Point2DType &p ) const
{
    /* The point is guaranteed to be inside the bounding box, so we're guaranteed to not index out of bounds. */
    Vector2DType vec = p - AABB[ 0 ];
    std::mdspan gridView( grid.data(), gridHeight, gridWidth );

    std::size_t i00 = std::floor( vec.y / gridSize );
    std::size_t j00 = std::floor( vec.x / gridSize );

    std::size_t i01 = i00 + 0;
    std::size_t j01 = j00 + 1;

    std::size_t i10 = i00 + 1;
    std::size_t j10 = j00 + 0;

    std::size_t i11 = i00 + 1;
    std::size_t j11 = j00 + 1;

    RealType fracY = ( vec.y - i00 * gridSize ) / gridSize;
    RealType fracX = ( vec.x - j00 * gridSize ) / gridSize;

    RealType p00 = gridView[ i00, j00 ];
    RealType p01 = gridView[ i01, j01 ];
    RealType p10 = gridView[ i10, j10 ];
    RealType p11 = gridView[ i11, j11 ];

    return p00 * ( 1 - fracY ) * ( 1 - fracX ) +
           p01 * ( 1 - fracY ) * ( fracX ) +
           p10 * ( fracY ) * ( 1 - fracX ) +
           p11 * ( fracY ) * ( fracX );

}

Vector2DType Curve2DQueriesClass::bilinearInterpolation2D( const std::vector< Vector2DType > &grid, const Point2DType &p ) const
{
    /* The point is guaranteed to be inside the bounding box, so we're guaranteed to not index out of bounds. */
    Vector2DType vec = p - AABB[ 0 ];
    std::mdspan gridView( grid.data(), gridHeight, gridWidth );

    std::size_t i00 = std::floor( vec.y / gridSize );
    std::size_t j00 = std::floor( vec.x / gridSize );

    std::size_t i01 = i00 + 0;
    std::size_t j01 = j00 + 1;

    std::size_t i10 = i00 + 1;
    std::size_t j10 = j00 + 0;

    std::size_t i11 = i00 + 1;
    std::size_t j11 = j00 + 1;

    RealType fracY = ( vec.y - i00 * gridSize ) / gridSize;
    RealType fracX = ( vec.x - j00 * gridSize ) / gridSize;

    Vector2DType p00 = gridView[ i00, j00 ];
    Vector2DType p01 = gridView[ i01, j01 ];
    Vector2DType p10 = gridView[ i10, j10 ];
    Vector2DType p11 = gridView[ i11, j11 ];

    return p00 * ( 1 - fracY ) * ( 1 - fracX ) +
           p01 * ( 1 - fracY ) * ( fracX ) +
           p10 * ( fracY ) * ( 1 - fracX ) +
           p11 * ( fracY ) * ( fracX );
}

RealType Curve2DQueriesClass::approxDistToBoundary( const Point2DType &p ) const
{
#ifndef USE_EXACT_CURVE_QUERY
    return bilinearInterpolation( distGrid, p );
#else
    return exactDistToBoundary( projections, p );
#endif
}

RealType Curve2DQueriesClass::approxHeightOnClosestBoundary( const Point2DType &p ) const
{
#ifndef USE_EXACT_CURVE_QUERY
    return bilinearInterpolation( heightGrid, p );
#else
    return exactClosesetHeightOnBoundary( curves, p );
#endif
}

Vector2DType Curve2DQueriesClass::approxDistToBoundaryGradient( const Point2DType &p ) const
{
#ifndef USE_EXACT_CURVE_QUERY
    return bilinearInterpolation2D( distGradGrid, p );
#else
    return exactDistToBoundaryGradient( projections, p );
#endif
}

Vector2DType Curve2DQueriesClass::approxHeightOnClosestBoundaryGradient( const Point2DType &p ) const
{
#ifndef USE_EXACT_CURVE_QUERY
    return bilinearInterpolation2D( heightGradGrid, p );
#else
    return exactClosestHeightOnBoundaryGradient( curves, p );
#endif
}

static inline RealType exactDistToBoundary( const std::vector< Polyline2DType > &curves,
                                            Point2DType p )
{
    RealType dist = INFINITY;
    for ( const auto &c : curves ) {
        std::size_t i = c.size() - 1;
        std::size_t j = 0;
        for ( ;j < c.size(); i = j++ ) {
            Point2DType p0 = c[ i ];
            Point2DType p1 = c[ j ];
            Vector2DType d = p1 - p0;
            Vector2DType diff = p - p0;
            RealType normalizer = vector2DdotProduct( d, d );
            if ( normalizer < EPS )
                continue;

            /* IF we divide by 0 something is srsly wrong, don't bother checking. */
            RealType t = vector2DdotProduct( diff, d ) / normalizer;
            t = std::clamp( t, 0.0, 1.0 );

            Point2DType projected = p0 + d * t;
            dist = std::min( dist, vector2Dlen( p - projected ) );
        }
    }

    return dist;
}

static inline Vector2DType exactDistToBoundaryGradient( const std::vector< Polyline2DType > &curves,
                                                        Point2DType p )
{
    RealType minDistSq = INFINITY;
    Point2DType closestPoint = { 0.0, 0.0 };
    for ( const auto &c : curves ) {
        std::size_t i = c.size() - 1;
        std::size_t j = 0;
        for ( ;j < c.size(); i = j++ ) {
            Point2DType p0 = c[ i ];
            Point2DType p1 = c[ j ];
            Vector2DType d = p1 - p0;
            Vector2DType diff = p - p0;
            RealType normalizer = vector2DdotProduct( d, d );
            if ( normalizer < EPS )
                continue;

            /* IF we divide by 0 something is srsly wrong, don't bother checking. */
            RealType t = vector2DdotProduct( diff, d ) / normalizer;
            t = std::clamp( t, 0.0, 1.0 );

            Point2DType projected = p0 + d * t;
            Vector2DType delta = p0 - projected;
            RealType distSq = vector2DdotProduct( delta, delta );
            if ( distSq <  minDistSq ) {
                minDistSq = distSq;
                closestPoint = projected;
            }
        }
    }
    if ( minDistSq < EPS * EPS )
        return { 0.0, 0.0 };

    return ( p - closestPoint ) * ( 1.0 / std::sqrt( minDistSq ) );
}


static inline Vector2DType exactClosestHeightOnBoundaryGradient( const std::vector< Polyline3DType > &curves,
                                                                 Point2DType p )
{
    RealType dist = INFINITY;
    Vector2DType res{ 0.0, 0.0 };

    for ( const auto &c : curves ) {
        std::size_t i = c.size() - 1;
        std::size_t j = 0;
        for ( ;j < c.size(); i = j++ ) {
            Point3DType p0 = c[ i ];
            Point3DType p1 = c[ j ];

            Vector2DType d = p1.xy() - p0.xy();
            Vector2DType diff = p - p0.xy();
            RealType normalizer = vector2DdotProduct( d, d );
            if ( normalizer < EPS )
                continue;

            /* IF we divide by 0 something is srsly wrong, don't bother checking. */
            RealType t = vector2DdotProduct( diff, d ) / normalizer;
            t = std::clamp( t, 0.0, 1.0 );

            Point2DType projected = p0.xy() + d * t;
            RealType len = vector2Dlen( p - projected );
            if ( len < dist ) {
                dist = len;
                RealType dz = p1.z - p0.z;
                res = d * ( dz / normalizer );
            }
        }
    }
    return res;
}

static inline RealType exactClosesetHeightOnBoundary( const std::vector< Polyline3DType > &curves, Point2DType p )
{
    RealType dist = INFINITY;
    RealType height = 0.0;

    for ( const auto &c : curves ) {
        std::size_t i = c.size() - 1;
        std::size_t j = 0;
        for ( ;j < c.size(); i = j++ ) {
            Point3DType p0 = c[ i ];
            Point3DType p1 = c[ j ];

            Vector2DType d = p1.xy() - p0.xy();
            Vector2DType diff = p - p0.xy();
            RealType normalizer = vector2DdotProduct( d, d );
            if ( normalizer < EPS )
                continue;

            /* IF we divide by 0 something is srsly wrong, don't bother checking. */
            RealType t = vector2DdotProduct( diff, d ) / normalizer;
            t = std::clamp( t, 0.0, 1.0 );

            Point2DType projected = p0.xy() + d * t;
            RealType len = vector2Dlen( p - projected );
            if ( len < dist ) {
                dist = len;
                height = p0.z + t * ( p1.z - p0.z );
            }
        }
    }
    return height;
}

static inline bool isInside(
    const Polyline2DType &boundary,
    const Point2DType &p,
    bool inside )
{
    const std::size_t n = boundary.size();
    if ( n < 3 )
        return false;
    for ( std::size_t i = 0, j = n - 1; i < n; j = i++ ) {
        const auto& a = boundary[ j ];
        const auto& b = boundary[ i ];

        // Check whether p lies on segment a-b.
        const RealType cross =
            ( p.x - a.x ) * ( b.y - a.y ) -
            ( p.y - a.y ) * ( b.x - a.x );

        const RealType scale = std::max({
            RealType( 1 ),
            std::abs( p.x ), std::abs( p.y ),
            std::abs( a.x ), std::abs( a.y ),
            std::abs( b.x ), std::abs( b.y )
        });

        const RealType eps =
            RealType( 32 ) * std::numeric_limits<RealType>::epsilon()
            * scale * scale;

        if ( std::abs( cross ) <= eps &&
            p.x >= std::min( a.x, b.x ) - eps / scale &&
            p.x <= std::max( a.x, b.x ) + eps / scale &&
            p.y >= std::min( a.y, b.y ) - eps / scale &&
            p.y <= std::max( a.y, b.y ) + eps / scale )
            return true;

        if ( ( a.y > p.y ) != ( b.y > p.y ) ) {
            const RealType xIntersect =
                a.x + ( p.y - a.y ) * ( b.x - a.x ) / ( b.y - a.y );

            if ( p.x < xIntersect )
                inside = !inside;
        }
    }

    return inside;
}

bool Curve2DQueriesClass::AABB2DIntersection( const AABB2DType &AABB ) const
{
    for ( const auto &c : originalProjections )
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
