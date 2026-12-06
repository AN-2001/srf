#include "triBvh.h"
#include "defs.h"
#include "geom.h"
#include <cmath>
#include <numeric>
#include <vector>

static constexpr std::size_t LEAF_SIZE = 4;

static inline int buildRecursive( std::vector< BVHNode >&nodes,
                                  std::vector< BVHLeaf > &leaves,
                                  auto begin,
                                  auto end,
                                  auto AABBs,
                                  auto centroids );
static inline void expandAABB( AABB2DType &AABB, const AABB2DType &other );
static inline void expandAABB( AABB2DType &AABB, const Point2DType &p );

TriangleBVH::TriangleBVH( std::span< AABB2DType > AABBs,
                          std::span< Point2DType > centroids ) :
    AABBs( AABBs ),
    centroids( centroids )
{
    topology = std::vector< int >( AABBs.size() );
    std::iota( topology.begin(), topology.end(), 0 );
    buildRecursive( nodes, leaves,
                    topology.begin(), topology.end(),
                    AABBs, centroids );
}


void TriangleBVH::queryAux( const AABB2DType &domain,
                            int node,
                            std::vector< int > &ret ) const
{
    if ( node == -1 )
        return;

    const BVHNode &ref = nodes[ node ];
    if ( !AABB2DIntersection( domain, ref.AABB ) )
        return;

    if ( ref.leafIndex >= 0 ) {
        for ( auto iter = leaves[ ref.leafIndex ].start; iter != leaves[ ref.leafIndex ].end; ++iter )
            if ( AABB2DIntersection( AABBs[ *iter ], domain ) )
                ret.push_back( *iter );
        return;
    }

    queryAux( domain, ref.left, ret );
    queryAux( domain, ref.right, ret );
}

std::vector< int > TriangleBVH::query( const AABB2DType &domain ) const
{
    std::vector< int > ret = {};
    queryAux( domain, 0, ret );
    return ret;
}

static int buildRecursive( std::vector< BVHNode > &nodes,
                           std::vector< BVHLeaf > &leaves,
                           auto begin,
                           auto end,
                           auto AABBs,
                           auto centroids )
{
    if ( end == begin )
        return -1;

    nodes.push_back( {} );
    BVHNode &newNode = nodes.back();
    int index = nodes.size() - 1;
    std::size_t numTris = end - begin;
    auto mid = begin + numTris / 2;

    AABB2DType centroidAABB( { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } );

    newNode.AABB = AABB2DType{ { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } };
    newNode.left = newNode.right = newNode.leafIndex = -1;

    for ( auto iter = begin; iter != end; ++iter ) {
        expandAABB( newNode.AABB, AABBs[ *iter ] );
        expandAABB( centroidAABB, centroids[ *iter ] );
    }

    if ( numTris <= LEAF_SIZE ) {
        newNode.left = -1;
        newNode.right = -1;
        leaves.emplace_back( begin, end );
        newNode.leafIndex = leaves.size() - 1;
        return index;
    }

    RealType width = centroidAABB[ 1 ].x - centroidAABB[ 0 ].x;
    RealType height = centroidAABB[ 1 ].y - centroidAABB[ 0 ].y;

    if ( width > height )
        std::nth_element( begin, mid, end, [&centroids]( int a, int b ) {
                return centroids[ a ].x < centroids[ b ].x;
                });
    else
        std::nth_element( begin, mid, end, [ &centroids ]( int a, int b ) {
                return centroids[ a ].y < centroids[ b ].y;
                });

    /* We stop using newNode here since the reference might get invalidated! */
    nodes[ index ].left = buildRecursive( nodes, leaves, begin, mid, AABBs, centroids );
    nodes[ index ].right = buildRecursive( nodes, leaves, mid, end, AABBs, centroids );

    return index;
}

void expandAABB( AABB2DType &AABB, const AABB2DType &other )
{
    AABB = AABB2DUnion( AABB, other );
}

void expandAABB( AABB2DType &AABB, const Point2DType &p )
{
    AABB[ 0 ].x = std::min( AABB[ 0 ].x, p.x );
    AABB[ 0 ].y = std::min( AABB[ 0 ].y, p.y );

    AABB[ 1 ].x = std::max( AABB[ 1 ].x, p.x );
    AABB[ 1 ].y = std::max( AABB[ 1 ].y, p.y );
}
