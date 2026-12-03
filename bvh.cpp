#include "bvh.h"
#include "defs.h"
#include "geom.h"
#include <cmath>

struct QuadPoint
{
    RealType a, b, c;
    RealType weight;
};

static constexpr QuadPoint QUAD_POINTS[7] =
{
    { 1.0 / 3.0,       1.0 / 3.0,       1.0 / 3.0,       0.225000000000000 },

    { 0.059715871789770, 0.470142064105115, 0.470142064105115, 0.132394152788506 },
    { 0.470142064105115, 0.059715871789770, 0.470142064105115, 0.132394152788506 },
    { 0.470142064105115, 0.470142064105115, 0.059715871789770, 0.132394152788506 },

    { 0.797426985353087, 0.101286507323456, 0.101286507323456, 0.125939180544827 },
    { 0.101286507323456, 0.797426985353087, 0.101286507323456, 0.125939180544827 },
    { 0.101286507323456, 0.101286507323456, 0.797426985353087, 0.125939180544827 }
};

static constexpr std::size_t LEAF_SIZE = 4;

static inline int buildRecursive( std::vector< BVHNode >&nodes, TriangleVectorIter begin, TriangleVectorIter end );
static inline void expandAABB( AABB2DType &AABB, const AABB2DType &other );
static inline void expandAABB( AABB2DType &AABB, const Point2DType &p );

static inline bool compareCentroidX( const IntegrationTriangleStruct &tri1, const IntegrationTriangleStruct &tri2 );
static inline bool compareCentroidY( const IntegrationTriangleStruct &tri1, const IntegrationTriangleStruct &tri2 );

TriangleBVH::TriangleBVH( const MeshStruct &mesh )
{
    triangles.reserve( mesh.triangles.size() );
    for ( const auto &[ t1, t2, t3 ] : mesh.triangles ) {
        Triangle2DType tri{ mesh.vertices[ t1 ].xy(), mesh.vertices[ t2 ].xy(), mesh.vertices[ t3 ].xy() };
        AABB2DType boundingBox = computeAABB( tri );
        Point2DType centroid{ ( tri.p1.x + tri.p2.x + tri.p3.x ) / 3.0,
                              ( tri.p1.y + tri.p2.y + tri.p3.y ) / 3.0 };
        std::vector< Point3DType > quadraturePoints;
        RealType area = Triangle2DArea( tri );
        quadraturePoints.reserve( sizeof( QUAD_POINTS ) / sizeof( QUAD_POINTS[ 0 ] )  );
        for ( const auto &q : QUAD_POINTS ) 
        {
            const RealType x =
                q.a * tri.p1.x +
                q.b * tri.p2.x +
                q.c * tri.p3.x;
            const RealType y =
                q.a * tri.p1.y +
                q.b * tri.p2.y +
                q.c * tri.p3.y;
            quadraturePoints.emplace_back( x, y, q.weight );
        }
        triangles.emplace_back( boundingBox, centroid, area, quadraturePoints );
    }
    buildRecursive( nodes, triangles.begin(), triangles.end() );
}


void TriangleBVH::queryAux( const AABB2DType &domain,
                            int node,
                            std::vector< IntegrationTriangleStruct > &ret ) const
{
    if ( node == -1 )
        return;

    const BVHNode &ref = nodes[ node ];
    if ( !AABB2DIntersection( domain, ref.AABB ) )
        return;

    if ( ref.isLeaf ) {
        for ( auto iter = ref.first; iter != ref.last; ++iter )
            if ( AABB2DIntersection( iter -> AABB, domain ) )
                ret.push_back( *iter );
        return;
    }

    queryAux( domain, ref.left, ret );
    queryAux( domain, ref.right, ret );
}

std::vector< IntegrationTriangleStruct > TriangleBVH::query( const AABB2DType &domain ) const
{
    std::vector< IntegrationTriangleStruct > ret = {};
    queryAux( domain, 0, ret );
    return ret;
}

static int buildRecursive( std::vector< BVHNode >&nodes, TriangleVectorIter begin, TriangleVectorIter end )
{
    if ( end == begin )
        return -1;

    nodes.push_back( {} );
    BVHNode &newNode = nodes.back();
    int index = nodes.size() - 1;
    std::size_t numTris = end - begin;
    TriangleVectorIter mid = begin + numTris / 2;

    AABB2DType centroidAABB( { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } );

    newNode.first = begin;
    newNode.last = end;
    newNode.AABB = AABB2DType{ { { INFINITY, INFINITY }, { -INFINITY, -INFINITY } } };
    newNode.isLeaf = false;
    newNode.left = newNode.right = -1;

    for ( auto iter = begin; iter != end; ++iter ) {
        expandAABB( newNode.AABB, iter -> AABB );
        expandAABB( centroidAABB, iter -> centroid );
    }

    if ( numTris <= LEAF_SIZE ) {
        newNode.left = -1;
        newNode.right = -1;
        newNode.isLeaf = true;
        return index;
    }

    RealType width = centroidAABB[ 1 ].x - centroidAABB[ 0 ].x;
    RealType height = centroidAABB[ 1 ].y - centroidAABB[ 0 ].y;

    if ( width > height )
        std::nth_element( newNode.first, mid, newNode.last, compareCentroidX );
    else
        std::nth_element( newNode.first, mid, newNode.last, compareCentroidY );

    /* We stop using newNode here since the reference might get invalidated! */
    nodes[ index ].left = buildRecursive( nodes, begin, mid );
    nodes[ index ].right = buildRecursive( nodes, mid, end );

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

static bool compareCentroidX( const IntegrationTriangleStruct &tri1, const IntegrationTriangleStruct &tri2 )
{
    return tri1.centroid.x < tri2.centroid.x;
}

static bool compareCentroidY( const IntegrationTriangleStruct &tri1, const IntegrationTriangleStruct &tri2 )
{
    return tri1.centroid.y < tri2.centroid.y;
}
