#include "surface.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <cstddef>
#include <vector>

struct QuadTreeEvalStruct {
    RealType value;
    Vector2DType gradient;
};

static constexpr RealType INFLUENCE_RADIUS = 3.0;
static constexpr bool isInside( QuadTreeNodeStruct *node, const Point2DType &point );
static constexpr QuadTreeEvalStruct evalQuadTree( QuadTreeNodeStruct *root, const Point2DType &point );
static constexpr QuadTreeNodeStruct* buildQuadTreeNode( QuadTreeNodeStruct *parent,
                                                        std::list< QuadTreeNodeStruct *> &list,
                                                        const AABB2DType &domain );
static constexpr QuadTreeNodeStruct *buildQuadTreeToDepth( QuadTreeNodeStruct *parent,
                                                           std::list< QuadTreeNodeStruct *> &list,
                                                           const Curve2DQueriesClass &curveQuery,
                                                           const AABB2DType &AABB,
                                                           std::size_t depth );
static void buildInfluenceNetworkAux( QuadTreeNodeStruct *root, QuadTreeNodeStruct *node, int depth );
static void buildInfluenceNetwork( QuadTreeNodeStruct *root );
static void AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                   const AABB2DType &AABB,
                                   std::size_t depth,
                                   std::vector< QuadTreeNodeStruct *> &ret );
static std::vector< QuadTreeNodeStruct *> AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                                                 const AABB2DType &AABB,
                                                                 std::size_t depth );

void SurfaceClass::buildDownToDepth( std::size_t depth )
{
    treeRoot = buildQuadTreeToDepth( nullptr, nodeList, curveQuery,
                                     curveQuery.AABB, depth );
    buildInfluenceNetwork( treeRoot );
}

SurfaceEvalStruct SurfaceClass::operator()( const Point2DType &point )
{
    QuadTreeEvalStruct funcVal = evalQuadTree( treeRoot, point );
    RealType dist = curveQuery.approxDistToBoundary( point );
    Vector2DType distGrad = curveQuery.approxDistToBoundaryGradient( point );

    RealType fallOff = 1.0 - computeGaussian( dist, 0.0, 0.05 );
    Vector2DType fallOffGrad = distGrad * ( -computeGaussianDerivative( dist, 0.0, 0.05 ) );

    RealType baseline = curveQuery.approxHeightOnClosestBoundary( point );

    Vector2DType baselineGrad = curveQuery.approxHeightOnClosestBoundaryGradient( point );

    SurfaceEvalStruct ret;

    ret.value = baseline + ( funcVal.value - baseline ) * fallOff;
    ret.gradient = baselineGrad +
                  ( funcVal.gradient - baselineGrad ) * fallOff +
                  ( funcVal.value - baseline ) * fallOffGrad;

    return ret;
}

static void AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                   const AABB2DType &AABB,
                                   std::size_t depth,
                                   std::vector< QuadTreeNodeStruct *> &ret )
{
    if ( !root )
        return;
    if ( !AABB2DIntersection( root -> state.domain, AABB ) )
        return;
    if ( depth == 0 ) {
        ret.push_back( root );
        return;
    }

    /* We hit a leaf before reaching depth! */
    if ( !root -> ne && !root -> nw && !root -> se && !root -> sw )
        ret.push_back( root );

    AABBRangeQueryAtDepth( root -> ne, AABB, depth - 1, ret );
    AABBRangeQueryAtDepth( root -> nw, AABB, depth - 1, ret );
    AABBRangeQueryAtDepth( root -> se, AABB, depth - 1, ret );
    AABBRangeQueryAtDepth( root -> sw, AABB, depth - 1, ret );
}

static std::vector< QuadTreeNodeStruct *> AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                                                 const AABB2DType &AABB,
                                                                 std::size_t depth )
{
    std::vector< QuadTreeNodeStruct *> ret;
    AABBRangeQueryAtDepth( root, AABB, depth, ret );
    return ret;
}

constexpr bool isInside( QuadTreeNodeStruct *node, const Point2DType &point )
{
    if ( !node )
        return false; 
    return AABB2DPointInside( node -> state.domain, point );
}

constexpr QuadTreeEvalStruct evalQuadTree( QuadTreeNodeStruct *root, const Point2DType &point )
{
    QuadTreeEvalStruct val{ 0.0, { 0.0, 0.0 } };
    if ( !isInside( root, point ) )
        return val;
    do {
        for ( const auto & influencer : root -> influencerNodes ) {
            if ( !Point2DInCircle( point, CircleType( influencer -> state.mu, influencer -> state.sigma * INFLUENCE_RADIUS ) ) )
                continue;
            val.value += influencer -> state.coefficient * computeGaussian( point, influencer -> state.mu, influencer -> state.sigma );
            val.gradient = val.gradient + influencer -> state.coefficient * computeGaussianGrad( point, influencer -> state.mu, influencer -> state.sigma );
        }
        if ( isInside( root -> ne, point ) )
            root = root -> ne;
        else if ( isInside( root -> nw, point ) )
            root = root -> nw;
        else if ( isInside( root -> se, point ) )
            root = root -> se;
        else if ( isInside( root -> sw, point ) )
            root = root -> sw;
        else
            root = nullptr;
    } while ( root );
    return val;
}

constexpr QuadTreeNodeStruct* buildQuadTreeNode( QuadTreeNodeStruct *parent,
                                                 std::list< QuadTreeNodeStruct *> &list,
                                                 const AABB2DType &domain )
{
    QuadTreeNodeStruct *ret = nullptr;

    ret = new QuadTreeNodeStruct();
    ret -> state.domain = domain;
    ret -> parent = parent;
    ret -> ne = ret -> nw = ret -> se = ret -> sw = nullptr;
    list.push_front( ret );
    ret -> listIter = list.begin();

    RealType u = ( rand() % 1000 ) / 1000.0;
    RealType v = ( rand() % 1000 ) / 1000.0;
    Point2DType loc{ domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u,
                     domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v };

    ret -> state.mu = loc;
    ret -> state.sigma = 0.15 * std::sqrt( (domain[ 1 ].x - domain[ 0 ].x) * (domain[ 1 ].y - domain[ 0 ].y) );
    ret -> state.coefficient = 0.25;
    ret -> influencerNodes = {};

    return ret;
}

constexpr QuadTreeNodeStruct *buildQuadTreeToDepth( QuadTreeNodeStruct *parent,
                                                    std::list< QuadTreeNodeStruct *> &list,
                                                    const Curve2DQueriesClass &curveQuery,
                                                    const AABB2DType &AABB,
                                                    std::size_t depth )
{
    if ( depth == 0 )
        return nullptr;

    QuadTreeNodeStruct *root = buildQuadTreeNode( parent, list, AABB );
    Point2DType mid = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5;

    AABB2DType nw{ AABB[ 0 ], mid };
    AABB2DType ne{ { { mid.x, AABB[ 0 ].y }, { AABB[ 1 ].x, mid.y } } };
    AABB2DType sw{ { { AABB[ 0 ].x, mid.y }, { mid.x, AABB[ 1 ].y } } };
    AABB2DType se{ mid, AABB[ 1 ] };

    if ( !curveQuery.AABB2DIntersection( AABB ) )
        return root;

    root -> nw = buildQuadTreeToDepth( root, list, curveQuery, nw, depth - 1 );
    root -> ne = buildQuadTreeToDepth( root, list, curveQuery, ne, depth - 1 );
    root -> sw = buildQuadTreeToDepth( root, list, curveQuery, sw, depth - 1 );
    root -> se = buildQuadTreeToDepth( root, list, curveQuery, se, depth - 1 );
    return root;
}

void buildInfluenceNetworkAux( QuadTreeNodeStruct *root, QuadTreeNodeStruct *node, int depth )
{
    if ( !node )
        return;

    CircleType circleOfInfluence( node -> state.mu, node -> state.sigma * INFLUENCE_RADIUS );
    AABB2DType AABB = computeAABB( circleOfInfluence );
    for ( auto *n : AABBRangeQueryAtDepth( root, AABB, depth ) )
        n -> influencerNodes.push_back( node );
    buildInfluenceNetworkAux( root, node -> ne, depth + 1 );
    buildInfluenceNetworkAux( root, node -> nw, depth + 1 );
    buildInfluenceNetworkAux( root, node -> se, depth + 1 );
    buildInfluenceNetworkAux( root, node -> sw, depth + 1 );
}

void buildInfluenceNetwork( QuadTreeNodeStruct *root )
{
    if ( !root )
        return;
    buildInfluenceNetworkAux( root, root, 0 );
}
