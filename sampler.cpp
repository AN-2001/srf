#include "sampler.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>
#include <cmath>
#include <mdspan>
#include "quadTree.h"
#include "random.h"
#include <stack>
#include <unordered_set>
#include <vector>

/* TODO: Consider builder a better abstraction here, not high priority since the mess is well contained. */
PointCloudType poissonDiskSampling( RNGClass &rng,
                                    const Curve2DQueriesClass &query,
                                    RealType r,
                                    std::size_t k )
{
    PointCloudType ret;
    const RealType gridSize = r / std::sqrt( 2 );
    std::size_t gridHeight = std::ceil( ( query.AABB[ 1 ].y - query.AABB[ 0 ].y  ) / gridSize );
    std::size_t gridWidth = std::ceil( ( query.AABB[ 1 ].x - query.AABB[ 0 ].x  ) / gridSize );

    std::vector< char > backgroundFlags( gridHeight * gridWidth, 0 );
    std::vector< Point2DType > backgroundGrid( gridHeight * gridWidth );

    std::mdspan< char, std::dextents< std::size_t, 2 > > flagsView( backgroundFlags.data(), gridHeight, gridWidth );
    std::mdspan< Point2DType, std::dextents< std::size_t, 2 > > gridView( backgroundGrid.data(), gridHeight, gridWidth );

    auto coordsToGrid = [&]( const Point2DType &p ) -> std::pair< std::size_t, std::size_t > {
        const auto i = std::min( static_cast< std::size_t >(
            ( p.y - query.AABB[0].y ) / gridSize), gridHeight - 1 );
        const auto j = std::min( static_cast< std::size_t >(
            ( p.x - query.AABB[0].x ) / gridSize), gridWidth - 1 );
        return {i, j};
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
            auto sample = p + rng.uniformAnnulusSampler( r );
            if ( !query.isInside( sample ) )
                continue;

            const auto &[ i, j ] = coordsToGrid( sample );
            if (                                             flagsView[ i, j ] || 
                ( i < gridHeight - 1 &&                      flagsView[ i + 1, j ] && vector2Dlen( sample - gridView[ i + 1, j ] ) < r ) ||
                ( j < gridWidth - 1 &&                       flagsView[ i, j + 1 ] && vector2Dlen( sample - gridView[ i, j + 1 ] ) < r ) ||
                ( i > 0 &&                                   flagsView[ i - 1, j ] && vector2Dlen( sample - gridView[ i - 1, j ] ) < r ) ||
                ( j > 0 &&                                   flagsView[ i, j - 1 ] && vector2Dlen( sample - gridView[ i, j - 1 ] ) < r ) ||
                ( i < gridHeight - 1 && j < gridWidth - 1 && flagsView[ i + 1, j + 1 ] && vector2Dlen( sample - gridView[ i + 1, j + 1 ] ) < r ) ||
                ( i < gridHeight - 1 && j > 0 &&             flagsView[ i + 1, j - 1 ] && vector2Dlen( sample - gridView[ i + 1, j - 1 ] ) < r ) ||
                ( i > 0 && j < gridWidth - 1 &&              flagsView[ i - 1, j + 1 ] && vector2Dlen( sample - gridView[ i - 1, j + 1 ] ) < r ) ||
                ( i > 0 && j > 0 &&                          flagsView[ i - 1, j - 1 ] && vector2Dlen( sample - gridView[ i - 1, j - 1 ] ) < r )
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

struct PointHash {
    RealType cellSize;

    std::size_t operator()( const Point2DType &p ) const
    {
        const auto x = static_cast<std::int64_t>(
            std::floor( p.x / cellSize )
        );
        const auto y = static_cast<std::int64_t>(
            std::floor( p.y / cellSize )
        );

        auto hx = std::hash<std::int64_t>{}( x );
        auto hy = std::hash<std::int64_t>{}( y );

        return hx ^ ( hy + 0x9e3779b9 + ( hx << 6 ) + ( hx >> 2 ) );
    }
};

struct PointEqual {
    RealType cellSize;

    bool operator()( const Point2DType &a, const Point2DType &b ) const
    {
        return std::floor( a.x / cellSize ) == std::floor( b.x / cellSize ) &&
               std::floor( a.y / cellSize ) == std::floor( b.y / cellSize );
    }
};

PointCloudType uniformSampling( const Curve2DQueriesClass &query, std::size_t gridSize )
{
    PointCloudType ret;
    std::unordered_set< Point2DType, PointHash, PointEqual > unique( 0, PointHash{ EPS }, PointEqual{ EPS } );

    for ( const auto &c : query.projections )
        for ( const auto &p : c ) 
            unique.insert( p );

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
            if ( unique.find( p ) != unique.end() )
                continue;
            if ( !query.isInside( p ) )
                continue;
            ret.push_back( p );
        }
    }
    return ret;
}

PointCloudType quadTreeSampling( const Curve2DQueriesClass &query,
                                 const QuadTree &quadTree,
                                 std::size_t rowPerNode, 
                                 std::size_t colPerNode )
{
    PointCloudType ret;
    std::unordered_set< Point2DType, PointHash, PointEqual > unique( 0, PointHash{ EPS }, PointEqual{ EPS } );

    for ( const auto &c : query.projections )
        for ( const auto &p : c ) 
            unique.insert( p );

    for ( const auto &node : quadTree.getLeaves() )
    {
        auto &domain = node -> domain;

        std::array< Point2DType, 4 > corners = {
            domain[ 0 ],
            { domain[ 1 ].x, domain[ 0 ].y },
            domain[ 1 ],
            { domain[ 0 ].x, domain[ 1 ].y }
        };
        if ( !query.isInside( corners[ 0 ] ) &&
             !query.isInside( corners[ 1 ] ) &&
             !query.isInside( corners[ 2 ] ) &&
             !query.isInside( corners[ 3 ] ) )
            continue;


        std::size_t i, j;
        for ( i = 0; i < rowPerNode; ++i ) {
            for ( j = 0; j < colPerNode; ++j ) {
                RealType v = ( RealType( j ) / (colPerNode - 1 ) );
                RealType u = ( RealType( i ) / (rowPerNode - 1 ) );

                Point2DType p( domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * v, 
                               domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * u );
                if ( unique.find( p ) != unique.end() )
                    continue;
                unique.insert( p );
                if ( query.isInside( p ) )
                    ret.push_back( p );
            }
        }
    }
    return ret;
}
