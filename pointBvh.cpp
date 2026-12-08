#include "pointBvh.h"
#include "bvhDefs.h"
#include "defs.h"
#include "geom.h"
#include "quadratureUnits.h"
#include <cmath>
#include <numeric>
#include <vector>

inline static int buildRecursive( std::vector< BVHNode >&nodes,
                                  std::vector< BVHLeaf > &leaves,
                                  auto begin,
                                  auto end,
                                  auto points );

PointBVH::PointBVH( std::span< QuadraturePointStruct > points ) :
    points( points )
{
    topology = std::vector< int >( points.size() );
    std::iota( topology.begin(), topology.end(), 0 );
    buildRecursive( nodes, leaves,
                    topology.begin(), topology.end(),
                    points );
}


void PointBVH::queryAux( const CircleType &c1,
                         const CircleType &c2,
                         int node,
                         std::vector< int > &ret ) const
{
    if ( node == -1 )
        return;

    const BVHNode &ref = nodes[ node ];
    if ( !AABB2DCircleIntersection( ref.AABB, c1 ) && !AABB2DCircleIntersection( ref.AABB, c2 ) )
        return;

    if ( ref.leafIndex >= 0 ) {
        for ( auto iter = leaves[ ref.leafIndex ].start; iter != leaves[ ref.leafIndex ].end; ++iter ) {
            Point2DType p( points[ *iter ].x, points[ *iter ].y );
            if ( Point2DInCircle( p, c1 ) || Point2DInCircle( p, c2 ) )
                ret.push_back( *iter );
        }
        return;
    }

    queryAux( c1, c2, ref.left, ret );
    queryAux( c1, c2, ref.right, ret );
}

std::vector< int > PointBVH::query( const CircleType &c1, const CircleType &c2 ) const
{
    std::vector< int > ret = {};
    queryAux( c1, c2, 0, ret );
    return ret;
}

static int buildRecursive( std::vector< BVHNode > &nodes,
                           std::vector< BVHLeaf > &leaves,
                           auto begin,
                           auto end,
                           auto points )
{
    if ( end == begin )
        return -1;

    nodes.push_back( {} );
    BVHNode &newNode = nodes.back();
    int index = nodes.size() - 1;
    std::size_t numTris = end - begin;
    auto mid = begin + numTris / 2;

    newNode.AABB = AABB2DType{ { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } };
    newNode.left = newNode.right = newNode.leafIndex = -1;

    for ( auto iter = begin; iter != end; ++iter )
        expandAABB( newNode.AABB, Point2DType( points[ *iter ].x, points[ *iter ].y ) );

    if ( numTris <= BVH_LEAF_SIZE ) {
        newNode.left = -1;
        newNode.right = -1;
        leaves.emplace_back( begin, end );
        newNode.leafIndex = leaves.size() - 1;
        return index;
    }

    RealType width = newNode.AABB[ 1 ].x - newNode.AABB[ 0 ].x;
    RealType height = newNode.AABB[ 1 ].y - newNode.AABB[ 0 ].y;

    if ( width > height )
        std::nth_element( begin, mid, end, [ &points ]( int a, int b ) {
                return points[ a ].x < points[ b ].x;
                });
    else
        std::nth_element( begin, mid, end, [ &points ]( int a, int b ) {
                return points[ a ].y < points[ b ].y;
                });

    /* We stop using newNode here since the reference might get invalidated! */
    nodes[ index ].left = buildRecursive( nodes, leaves, begin, mid, points );
    nodes[ index ].right = buildRecursive( nodes, leaves, mid, end, points );

    return index;
}
