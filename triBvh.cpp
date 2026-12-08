#include "triBvh.h"
#include "defs.h"
#include "geom.h"
#include <cmath>
#include <numeric>
#include <vector>

static inline int buildRecursive( std::vector< BVHNode >&nodes,
                                  std::vector< BVHLeaf > &leaves,
                                  auto begin,
                                  auto end,
                                  auto AABBs,
                                  auto centroids );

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


void TriangleBVH::queryAux( const CircleType &c1,
                            const CircleType &c2,
                            int node,
                            std::vector< int > &ret ) const
{
    if ( node == -1 )
        return;

    const BVHNode &ref = nodes[ node ];
    if ( !AABB2DCircleIntersection( ref.AABB, c1 ) &&
            !AABB2DCircleIntersection( ref.AABB, c2 ) )
        return;

    if ( ref.leafIndex >= 0 ) {
        for ( auto iter = leaves[ ref.leafIndex ].start; iter != leaves[ ref.leafIndex ].end; ++iter )
            if ( AABB2DCircleIntersection( AABBs[ *iter ], c1 ) ||
                    AABB2DCircleIntersection( AABBs[ *iter ], c2 ) )
                ret.push_back( *iter );
        return;
    }

    queryAux( c1, c2, ref.left, ret );
    queryAux( c1, c2, ref.right, ret );
}

std::vector< int > TriangleBVH::query( const CircleType &c1, const CircleType &c2 ) const
{
    std::vector< int > ret = {};
    queryAux( c1, c2, 0, ret );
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

    if ( numTris <= BVH_LEAF_SIZE ) {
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
