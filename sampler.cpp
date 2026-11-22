#include "sampler.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <mdspan>
#include <random>
#include <stack>
#include <vector>

static std::random_device rd{};
static std::mt19937 gen{ rd() };
static std::uniform_real_distribution< RealType > dist{ 0.0, 1.0 };
static constexpr RealType pi = std::numbers::pi_v< RealType >;

static inline Point2DType uniformAnnulusSampler( RealType r )
{
    RealType u = dist( gen ),
             v = dist( gen ),
             rho = r * std::sqrt( 1 + 3 * u ),
             theta = v * pi * 2;
    return { rho * cos( theta ), rho * sin( theta ) };
}

static inline bool isInside(
    const Polyline2DType &boundary,
    const Point2DType &p,
    bool inside = false )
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

static inline bool isInside(
    const std::vector< Polyline2DType > &boundary,
    const Point2DType &p )
{
    bool inside = false;
    for ( const auto &b : boundary )
        inside = isInside( b, p, inside );
    return inside;
}

static inline RealType exactDistToBoundary( const std::vector< Polyline2DType > &boundary,
                                            Point2DType &p )
{
    RealType dist = INFINITY;
    for ( const auto &c : boundary ) {
        std::size_t i = c.size() - 1;
        std::size_t j = 0;
        for ( ;j < c.size(); i = j++ ) {
            Point2DType p0 = c[ i ];
            Point2DType p1 = c[ j ];
            Point2DType d = p1 - p0;
            Point2DType diff = p - p0;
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

std::vector< RealType > computeDistanceGrid( const std::vector< Polyline2DType >  &boundary,
                                                           const AABB2DType &AABB,
                                                           RealType r )
{
    /* Calculate the distance to the boundary from each grid point, this is expensive is only done once. */
    const RealType gridSize = r / std::sqrt( 2 );
    const std::size_t gridWidth = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].x - AABB[ 0 ].x ) / gridSize ) + 1 );
    const std::size_t gridHeight = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].y - AABB[ 0 ].y ) / gridSize ) + 1 );
    std::vector< RealType > distanceGrid( gridHeight * gridWidth );
    std::mdspan< RealType, std::dextents< std::size_t, 2 > > gridView( distanceGrid.data(), gridHeight, gridWidth );

    for ( std::size_t i = 0; i < gridHeight; i++ ) {
        for ( std::size_t j = 0; j < gridWidth; j++ ) {
            Point2DType p = Point2DType{ j * gridSize,  i * gridSize } + AABB[ 0 ];
            gridView[ i, j ] = exactDistToBoundary( boundary, p );
        }
    }

    return distanceGrid;
}

RealType approxDistToBoundary( const std::mdspan< RealType, std::dextents< std::size_t, 2 > > gridView, RealType gridSize, const Point2DType &point )
{

    /* The point is guaranteed to be inside the bounding box, so we're guaranteed to not index out of bounds. */
    std::size_t i00 = std::floor( point.y / gridSize );
    std::size_t j00 = std::floor( point.x / gridSize );

    std::size_t i01 = i00 + 0;
    std::size_t j01 = j00 + 1;

    std::size_t i10 = i00 + 1;
    std::size_t j10 = j00 + 0;

    std::size_t i11 = i00 + 1;
    std::size_t j11 = j00 + 1;

    RealType fracY = ( point.y - i00 * gridSize ) / gridSize;
    RealType fracX = ( point.x - j00 * gridSize ) / gridSize;

    RealType p00 = gridView[ i00, j00 ];
    RealType p01 = gridView[ i01, j01 ];
    RealType p10 = gridView[ i10, j10 ];
    RealType p11 = gridView[ i11, j11 ];

    return p00 * ( 1 - fracY ) * ( 1 - fracX ) +
           p01 * ( 1 - fracY ) * ( fracX ) +
           p10 * ( fracY ) * ( 1 - fracX ) +
           p11 * ( fracY ) * ( fracX );
}

PointCloudType poissonDiskSampling( const std::vector< Polyline2DType > &boundary,
                                    RealType r,
                                    std::size_t k )
{
    PointCloudType ret;
    const RealType gridSize = r / std::sqrt( 2 );
    const RealType rr = r * r;
    const AABB2DType AABB = computeAABB( boundary );
    const std::size_t gridWidth = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].x - AABB[ 0 ].x ) / gridSize ) );
    const std::size_t gridHeight = static_cast< std::size_t >( std::ceil( ( AABB[ 1 ].y - AABB[ 0 ].y ) / gridSize ) );
    /* Each grid cell contains at most one point, so we can represnt it as a char( I'd prefer bool but vector of bool is fucked ). */
    std::vector< char > backgroundFlags( gridHeight * gridWidth, 0 );
    std::vector< Point2DType > backgroundGrid( gridHeight * gridWidth );
    std::vector< RealType > distGrid = computeDistanceGrid( boundary, AABB, r );

    std::mdspan< char, std::dextents< std::size_t, 2 > > flagsView( backgroundFlags.data(), gridHeight, gridWidth );
    std::mdspan< Point2DType, std::dextents< std::size_t, 2 > > gridView( backgroundGrid.data(), gridHeight, gridWidth );
    std::mdspan< RealType, std::dextents< std::size_t, 2 > > distGridView( distGrid.data(), gridHeight, gridWidth );

    auto coordsToGrid = [&]( const Point2DType &p ) -> std::pair< std::size_t, std::size_t > {
        const auto i = std::min( static_cast< std::size_t >(
            ( p.y - AABB[0].y ) / gridSize), gridHeight - 1 );
        const auto j = std::min( static_cast< std::size_t >(
            ( p.x - AABB[0].x ) / gridSize), gridWidth - 1 );
        return {i, j};
    };
    auto distSqr = [&]( const Point2DType &p1, const Point2DType &p2 ) -> RealType {
        return ( p1.x - p2.x ) * ( p1.x - p2.x ) + ( p1.y - p2.y ) * ( p1.y - p2.y );
    };

    std::stack< Point2DType > activeList;
    for ( const auto &c : boundary ) {
        for ( const auto &p : c ) {
            const auto &[ i, j ] = coordsToGrid( p );
            activeList.push( p );
            flagsView[ i, j ] = 1;
            gridView[ i, j ] = p;
        }
    }

    while ( !activeList.empty() ) {
        const Point2DType p = activeList.top();

        std::size_t attempts = 0;
        for ( ; attempts < k; ++attempts ) {
            auto sample = p + uniformAnnulusSampler( r );
            if ( !isInside( boundary, sample ) )
                continue;

            const auto &[ i, j ] = coordsToGrid( sample );
            if (                                             flagsView[ i, j ] || 
                ( i < gridHeight - 1 &&                      flagsView[ i + 1, j ] && distSqr( sample, gridView[ i + 1, j ] ) < rr ) ||
                ( j < gridWidth - 1 &&                       flagsView[ i, j + 1 ] && distSqr( sample, gridView[ i, j + 1 ] ) < rr ) ||
                ( i > 0 &&                                   flagsView[ i - 1, j ] && distSqr( sample, gridView[ i - 1, j ] ) < rr ) ||
                ( j > 0 &&                                   flagsView[ i, j - 1 ] && distSqr( sample, gridView[ i, j - 1 ] ) < rr ) ||
                ( i < gridHeight - 1 && j < gridWidth - 1 && flagsView[ i + 1, j + 1 ] && distSqr( sample, gridView[ i + 1, j + 1 ] ) < rr ) ||
                ( i < gridHeight - 1 && j > 0 &&             flagsView[ i + 1, j - 1 ] && distSqr( sample, gridView[ i + 1, j - 1 ] ) < rr ) ||
                ( i > 0 && j < gridWidth - 1 &&              flagsView[ i - 1, j + 1 ] && distSqr( sample, gridView[ i - 1, j + 1 ] ) < rr ) ||
                ( i > 0 && j > 0 &&                          flagsView[ i - 1, j - 1 ] && distSqr( sample, gridView[ i - 1, j - 1 ] ) < rr )
               ) 
                continue;

            ret.push_back( sample );
            activeList.push( sample );
            flagsView[ i, j ] = 1;
            gridView[ i, j ] = sample;
            break;
        }
        if ( attempts == k ) 
            activeList.pop();
    }

    return ret;
}
