#include "sampler.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>
#include <cmath>
#include <mdspan>
#include <random>
#include <stack>
#include <vector>

static std::random_device rd{};
static std::mt19937 gen{ rd() };
static std::uniform_real_distribution< RealType > dist{ 0.0, 1.0 };
static constexpr RealType pi = std::numbers::pi_v< RealType >;

static inline Vector2DType uniformAnnulusSampler( RealType r )
{
    RealType u = dist( gen ),
             v = dist( gen ),
             rho = r * std::sqrt( 1 + 3 * u ),
             theta = v * pi * 2;
    return { rho * cos( theta ), rho * sin( theta ) };
}

/* TODO: Consider builder a better abstraction here, not high priority since the mess is well contained. */
PointCloudType poissonDiskSampling( const Curve2DQueriesClass &query,
                                    RealType r,
                                    std::size_t k )
{
    PointCloudType ret;
    const RealType gridSize = r / std::sqrt( 2 );
    const RealType rr = r * r;
    std::vector< char > backgroundFlags( query.gridHeight * query.gridWidth, 0 );
    std::vector< Point2DType > backgroundGrid( query.gridHeight * query.gridWidth );

    std::mdspan< char, std::dextents< std::size_t, 2 > > flagsView( backgroundFlags.data(), query.gridHeight, query.gridWidth );
    std::mdspan< Point2DType, std::dextents< std::size_t, 2 > > gridView( backgroundGrid.data(), query.gridHeight, query.gridWidth );

    auto coordsToGrid = [&]( const Point2DType &p ) -> std::pair< std::size_t, std::size_t > {
        const auto i = std::min( static_cast< std::size_t >(
            ( p.y - query.AABB[0].y ) / gridSize), query.gridHeight - 1 );
        const auto j = std::min( static_cast< std::size_t >(
            ( p.x - query.AABB[0].x ) / gridSize), query.gridWidth - 1 );
        return {i, j};
    };
    auto distSqr = [&]( const Point2DType &p1, const Point2DType &p2 ) -> RealType {
        return ( p1.x - p2.x ) * ( p1.x - p2.x ) + ( p1.y - p2.y ) * ( p1.y - p2.y );
    };

    std::stack< Point2DType > activeList;
    for ( const auto &c : query.projections ) {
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
            if ( !query.isInside( sample ) )
                continue;

            const auto &[ i, j ] = coordsToGrid( sample );
            if (                                                         flagsView[ i, j ] || 
                ( i < query.gridHeight - 1 &&                            flagsView[ i + 1, j ] && distSqr( sample, gridView[ i + 1, j ] ) < rr ) ||
                ( j < query.gridWidth - 1 &&                             flagsView[ i, j + 1 ] && distSqr( sample, gridView[ i, j + 1 ] ) < rr ) ||
                ( i > 0 &&                                               flagsView[ i - 1, j ] && distSqr( sample, gridView[ i - 1, j ] ) < rr ) ||
                ( j > 0 &&                                               flagsView[ i, j - 1 ] && distSqr( sample, gridView[ i, j - 1 ] ) < rr ) ||
                ( i < query.gridHeight - 1 && j < query.gridWidth - 1 && flagsView[ i + 1, j + 1 ] && distSqr( sample, gridView[ i + 1, j + 1 ] ) < rr ) ||
                ( i < query.gridHeight - 1 && j > 0 &&                   flagsView[ i + 1, j - 1 ] && distSqr( sample, gridView[ i + 1, j - 1 ] ) < rr ) ||
                ( i > 0 && j < query.gridWidth - 1 &&                    flagsView[ i - 1, j + 1 ] && distSqr( sample, gridView[ i - 1, j + 1 ] ) < rr ) ||
                ( i > 0 && j > 0 &&                                      flagsView[ i - 1, j - 1 ] && distSqr( sample, gridView[ i - 1, j - 1 ] ) < rr )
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

PointCloudType uniformSampling( const Curve2DQueriesClass &query, std::size_t gridSize )
{
    PointCloudType ret;
    RealType distX = ( query.AABB[ 1 ].x - query.AABB[ 0 ].x ) / gridSize;
    RealType distY = distX * std::sqrt( 3 ) / 2.0;
    std::size_t numPointsX = gridSize;
    std::size_t numPointsY = ( query.AABB[ 1 ].y - query.AABB[ 0 ].y ) / distY;
    distY = ( query.AABB[ 1 ].y - query.AABB[ 0 ].y ) / numPointsY;

    for ( std::size_t i = 0; i < numPointsY; ++i ) {
         RealType offset = ( i % 2 == 0 ) ? 0.0 : distX * 0.5;
        for ( std::size_t j = 0; j < numPointsX; ++j ) {
            Vector2DType v( j * distX + offset, i * distY );
            Point2DType p = query.AABB[ 0 ] + v;
            if ( query.approxDistToBoundary( p ) < EPS )
                continue;
            if ( !query.isInside( p ) )
                continue;
            ret.push_back( p );
        }
    }
    return ret;
}
