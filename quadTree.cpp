#include "surface.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <cassert>
#include <cstddef>
#include <vector>

/* CURRENTLY UNUSED */

struct QuadTreeEvalStruct {
    RealType value;
    Vector2DType gradient;
};

static constexpr bool isInside( QuadTreeNodeStruct *node, const Point2DType &point );
static constexpr QuadTreeEvalStruct evalQuadTree( QuadTreeNodeStruct *root,
                                                  const Point2DType &point,
                                                  const QuadTreeNodeStruct *excluded = nullptr );
static constexpr QuadTreeNodeStruct* buildQuadTreeNode( QuadTreeNodeStruct *parent,
                                                        std::vector< QuadTreeNodeStruct *> &vector,
                                                        const AABB2DType &domain );
static constexpr QuadTreeNodeStruct *buildQuadTreeToDepth( QuadTreeNodeStruct *parent,
                                                           std::vector< QuadTreeNodeStruct *> &vector,
                                                           std::list< QuadTreeNodeStruct *> &leafList,
                                                           const Curve2DQueriesClass &curveQuery,
                                                           const AABB2DType &AABB,
                                                           int depth );
static bool isLeaf( QuadTreeNodeStruct *node );
static bool needsToBeSplit( QuadTreeNodeStruct *node );
static QuadTreeNodeStruct *findNorthernNeighbor( QuadTreeNodeStruct *node );
static QuadTreeNodeStruct *findSouthernNeighbor( QuadTreeNodeStruct *node );
static QuadTreeNodeStruct *findEasternNeighbor( QuadTreeNodeStruct *node );
static QuadTreeNodeStruct *findWesternNeighbor( QuadTreeNodeStruct *node );
static void balanceTree( std::vector< QuadTreeNodeStruct *> &nodeVector,
                         std::list< QuadTreeNodeStruct *> &leaves );
static void splitNode( std::vector< QuadTreeNodeStruct *> &nodeVector,
                       std::list< QuadTreeNodeStruct *> &leafList,
                       QuadTreeNodeStruct *node );
static void addNeighborsThatNeedToBeSplit( std::list< QuadTreeNodeStruct *> &workQueue,
                                           QuadTreeNodeStruct *node );

static void buildInfluenceNetworkAux( QuadTreeNodeStruct *root, QuadTreeNodeStruct *node, int depth );
static void buildInfluenceNetwork( QuadTreeNodeStruct *root );
static void AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                   const AABB2DType &AABB,
                                   std::size_t depth,
                                   std::vector< QuadTreeNodeStruct *> &ret );
static void leafQuery( const AABB2DType &AABB, QuadTreeNodeStruct *node, std::vector< QuadTreeNodeStruct *> &leaves );
static int findDepth( QuadTreeNodeStruct *node );
static void clearInfluenceNetwork( QuadTreeNodeStruct *root );
static std::vector< QuadTreeNodeStruct *> AABBRangeQueryAtDepth( QuadTreeNodeStruct *root,
                                                                 const AABB2DType &AABB,
                                                                 std::size_t depth );

void SurfaceClass::buildDownToDepth( int depth )
{
    treeRoot = buildQuadTreeToDepth( nullptr, nodeVector, leafList, curveQuery,
                                     curveQuery.AABB, depth );
    balanceTree( nodeVector, leafList );
    buildInfluenceNetwork( treeRoot );
}

void SurfaceClass::recomputeInfluenceNetwork()
{
    clearInfluenceNetwork( treeRoot );
    buildInfluenceNetwork( treeRoot );
}

SurfaceEvalStruct SurfaceClass::operator()( const Point2DType &point, const QuadTreeNodeStruct *excluded ) const
{
    QuadTreeEvalStruct funcVal = evalQuadTree( treeRoot, point, excluded );
    RealType dist = curveQuery.approxDistToBoundary( point );
    Vector2DType distGrad = curveQuery.approxDistToBoundaryGradient( point );

    RealType fallOff = 1.0 - computeGaussian( dist, 0.0, blendingRadius );
    Vector2DType fallOffGrad = distGrad * ( -computeGaussianDerivative( dist, 0.0, blendingRadius ) );

    RealType baseline = curveQuery.approxHeightOnClosestBoundary( point );

    Vector2DType baselineGrad = curveQuery.approxHeightOnClosestBoundaryGradient( point );

    SurfaceEvalStruct ret;

    ret.value = baseline + ( funcVal.value - baseline ) * fallOff;
    ret.gradient = baselineGrad +
                  ( funcVal.gradient - baselineGrad ) * fallOff +
                  ( funcVal.value - baseline ) * fallOffGrad;

    return ret;
}

SurfaceEvalStruct SurfaceClass::evalSingleState( const StateComponentStruct &state, const Point2DType &point ) const
{
    QuadTreeEvalStruct funcVal;
    if ( !Point2DInCircle( point, CircleType( state.mu, state.sigma * INFLUENCE_RADIUS ) ) )
        return { 0.0, {0.0, 0.0} };

    funcVal.value = state.coefficient * computeGaussian( point, state.mu, state.sigma );
    funcVal.gradient = state.coefficient * computeGaussianGrad( point, state.mu, state.sigma );

    RealType dist = curveQuery.approxDistToBoundary( point );
    Vector2DType distGrad = curveQuery.approxDistToBoundaryGradient( point );

    RealType fallOff = 1.0 - computeGaussian( dist, 0.0, blendingRadius );
    Vector2DType fallOffGrad = distGrad * ( -computeGaussianDerivative( dist, 0.0, blendingRadius ) );

    RealType baseline = curveQuery.approxHeightOnClosestBoundary( point );

    Vector2DType baselineGrad = curveQuery.approxHeightOnClosestBoundaryGradient( point );

    SurfaceEvalStruct ret;

    ret.value = baseline + ( funcVal.value - baseline ) * fallOff;
    ret.gradient = baselineGrad +
                  ( funcVal.gradient - baselineGrad ) * fallOff +
                  ( funcVal.value - baseline ) * fallOffGrad;
    return ret;
}

std::vector< QuadTreeNodeStruct * > SurfaceClass::leafQuery( const AABB2DType &AABB ) const
{
    std::vector< QuadTreeNodeStruct * > leaves;
    ::leafQuery( AABB, treeRoot, leaves );
    return leaves;
}

void SurfaceClass::recomputeInfluence( QuadTreeNodeStruct *node )
{
    if ( !node )
        return;
    for ( const auto &[ n, iter ] : node -> influenceeNodes )
        n -> influencerNodes.erase( iter );
    node -> influenceeNodes.clear();

    CircleType circleOfInfluence( node -> state.mu, node -> state.sigma * INFLUENCE_RADIUS );
    AABB2DType AABB = computeAABB( circleOfInfluence );
    for ( auto *n : AABBRangeQueryAtDepth( treeRoot, AABB, findDepth( node ) ) ) {
        n -> influencerNodes.push_front( node );
        node -> influenceeNodes.emplace_back( n, n -> influencerNodes.begin() );
    }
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
    if ( isLeaf( root ) )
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

constexpr QuadTreeEvalStruct evalQuadTree( QuadTreeNodeStruct *root,
                                           const Point2DType &point,
                                           const QuadTreeNodeStruct *excluded )
{
    QuadTreeEvalStruct val{ 0.0, { 0.0, 0.0 } };
    do {
        for ( const auto & influencer : root -> influencerNodes ) {
            if ( influencer == excluded ||
                    !Point2DInCircle( point, CircleType( influencer -> state.mu, influencer -> state.sigma * INFLUENCE_RADIUS ) ) )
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
                                                 std::vector< QuadTreeNodeStruct *> &vector,
                                                 const AABB2DType &domain )
{
    QuadTreeNodeStruct *ret = nullptr;

    ret = new QuadTreeNodeStruct();
    ret -> state.domain = domain;
    ret -> parent = parent;
    ret -> ne = ret -> nw = ret -> se = ret -> sw = nullptr;

    vector.push_back( ret );

    ret -> state.mu = domain[ 0 ] + ( domain[ 1 ] - domain[ 0 ] ) * 0.5f;
    ret -> state.sigma = std::sqrt( ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y ) ) * 0.5;
    ret -> state.coefficient = 0.0;
    ret -> influencerNodes = {};
    ret -> influenceeNodes = {};

    return ret;
}

void splitNode( std::vector< QuadTreeNodeStruct *> &nodeVector,
                std::list< QuadTreeNodeStruct *> &leafList,
                QuadTreeNodeStruct *node )
{
    if ( !node )
        return;

    AABB2DType &AABB = node -> state.domain;

    Point2DType mid = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5;

    AABB2DType nw{ AABB[ 0 ], mid };
    AABB2DType ne{ { { mid.x, AABB[ 0 ].y }, { AABB[ 1 ].x, mid.y } } };
    AABB2DType sw{ { { AABB[ 0 ].x, mid.y }, { mid.x, AABB[ 1 ].y } } };
    AABB2DType se{ mid, AABB[ 1 ] };

    node -> nw = buildQuadTreeNode( node, nodeVector, nw );
    node -> ne = buildQuadTreeNode( node, nodeVector, ne );
    node -> sw = buildQuadTreeNode( node, nodeVector, sw );
    node -> se = buildQuadTreeNode( node, nodeVector, se );
    leafList.erase( node -> leafListIter );
}

constexpr QuadTreeNodeStruct *buildQuadTreeToDepth( QuadTreeNodeStruct *parent,
                                                    std::vector< QuadTreeNodeStruct *> &vector,
                                                    std::list< QuadTreeNodeStruct *> &leafList,
                                                    const Curve2DQueriesClass &curveQuery,
                                                    const AABB2DType &AABB,
                                                    int depth )
{
    if ( depth == -1 )
        return nullptr;

    QuadTreeNodeStruct *root = buildQuadTreeNode( parent, vector, AABB );
    Point2DType mid = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5;

    AABB2DType nw{ AABB[ 0 ], mid };
    AABB2DType ne{ { { mid.x, AABB[ 0 ].y }, { AABB[ 1 ].x, mid.y } } };
    AABB2DType sw{ { { AABB[ 0 ].x, mid.y }, { mid.x, AABB[ 1 ].y } } };
    AABB2DType se{ mid, AABB[ 1 ] };

    if ( depth == 0 || !curveQuery.AABB2DIntersection( AABB ) ) {
        leafList.push_front( root );
        root -> leafListIter = leafList.begin();
        return root;
    }

    root -> nw = buildQuadTreeToDepth( root, vector, leafList, curveQuery, nw, depth - 1 );
    root -> ne = buildQuadTreeToDepth( root, vector, leafList, curveQuery, ne, depth - 1 );
    root -> sw = buildQuadTreeToDepth( root, vector, leafList, curveQuery, sw, depth - 1 );
    root -> se = buildQuadTreeToDepth( root, vector, leafList, curveQuery, se, depth - 1 );
    return root;
}

void buildInfluenceNetworkAux( QuadTreeNodeStruct *root, QuadTreeNodeStruct *node, int depth )
{
    if ( !node )
        return;

    CircleType circleOfInfluence( node -> state.mu, node -> state.sigma * INFLUENCE_RADIUS );

    AABB2DType AABB = computeAABB( circleOfInfluence );
    for ( auto *n : AABBRangeQueryAtDepth( root, AABB, depth ) ) {
        n -> influencerNodes.push_front( node );
        node -> influenceeNodes.emplace_back( n, n -> influencerNodes.begin() );
    }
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


QuadTreeNodeStruct *findNorthernNeighbor( QuadTreeNodeStruct *node )
{
    if ( !node )
        return nullptr;
    /* Root has no neighbors. */
    if ( !node -> parent )
        return nullptr;
    QuadTreeNodeStruct *parent = node -> parent;
    if ( node == parent -> sw )
        return parent -> nw;
    if ( node == parent -> se )
        return parent -> ne;
    QuadTreeNodeStruct *northOfParent = findNorthernNeighbor( parent );
    if ( !northOfParent || isLeaf( northOfParent ) )
        return northOfParent;
    if ( node == parent -> nw )
        return northOfParent -> sw;
    return northOfParent -> se;
}

QuadTreeNodeStruct *findSouthernNeighbor( QuadTreeNodeStruct *node )
{
    if ( !node )
        return nullptr;
    /* Root has no neighbors. */
    if ( !node -> parent )
        return nullptr;
    QuadTreeNodeStruct *parent = node -> parent;
    if ( node == parent -> nw )
        return parent -> sw;
    if ( node == parent -> ne )
        return parent -> se;
    QuadTreeNodeStruct *southOfParent = findSouthernNeighbor( parent );
    if ( !southOfParent || isLeaf( southOfParent ) )
        return southOfParent;
    if ( node == parent -> sw )
        return southOfParent -> nw;
    return southOfParent -> ne;
}

QuadTreeNodeStruct *findEasternNeighbor( QuadTreeNodeStruct *node )
{
    if ( !node )
        return nullptr;
    /* Root has no neighbors. */
    if ( !node -> parent )
        return nullptr;
    QuadTreeNodeStruct *parent = node -> parent;
    if ( node == parent -> nw )
        return parent -> ne;
    if ( node == parent -> sw )
        return parent -> se;
    QuadTreeNodeStruct *eastOfParent = findEasternNeighbor( parent );
    if ( !eastOfParent || isLeaf( eastOfParent ) )
        return eastOfParent;
    if ( node == parent -> ne )
        return eastOfParent -> nw;
    return eastOfParent -> sw;
}

QuadTreeNodeStruct *findWesternNeighbor( QuadTreeNodeStruct *node )
{
    if ( !node )
        return nullptr;
    /* Root has no neighbors. */
    if ( !node -> parent )
        return nullptr;
    QuadTreeNodeStruct *parent = node -> parent;
    if ( node == parent -> ne )
        return parent -> nw;
    if ( node == parent -> se )
        return parent -> sw;
    QuadTreeNodeStruct *westOfParent = findWesternNeighbor( parent );
    if ( !westOfParent || isLeaf( westOfParent ) )
        return westOfParent;
    if ( node == parent -> nw )
        return westOfParent -> ne;
    return westOfParent -> se;
}

bool isLeaf( QuadTreeNodeStruct *node )
{
    if ( !node )
        return false;
    return !node -> ne; /* If one child is not set, then they're all not set! */
}

bool needsToBeSplit( QuadTreeNodeStruct *node )
{
    /* We might double insert something in the work queue, then we'd be "splitting" twice. Protect with this */
    if ( !isLeaf( node ) )
        return false;

    QuadTreeNodeStruct *northern = findNorthernNeighbor( node );
    QuadTreeNodeStruct *southern = findSouthernNeighbor( node );
    QuadTreeNodeStruct *eastern = findEasternNeighbor( node );
    QuadTreeNodeStruct *western = findWesternNeighbor( node );

    if ( northern && !isLeaf( northern ) && ( !isLeaf( northern -> sw ) || !isLeaf( northern -> se ) ) )
        return true;
    if ( southern && !isLeaf( southern ) && ( !isLeaf( southern -> nw ) || !isLeaf( southern -> ne ) ) )
        return true;
    if ( eastern && !isLeaf( eastern ) && ( !isLeaf( eastern -> nw ) || !isLeaf( eastern -> sw ) ) )
        return true;
    if ( western && !isLeaf( western ) && ( !isLeaf( western -> ne ) || !isLeaf( western -> se ) ) )
        return true;
    return false;
}

void balanceTree( std::vector< QuadTreeNodeStruct *> &nodeVector,
                  std::list< QuadTreeNodeStruct *> &leaves )
{
    std::list< QuadTreeNodeStruct *> workQueue( leaves );

    while ( !workQueue.empty() ) {
        QuadTreeNodeStruct *node = workQueue.front();
        workQueue.pop_front();

        if ( needsToBeSplit( node ) ) {

            splitNode( nodeVector, leaves, node );

            leaves.push_front( node -> nw );
            node -> nw -> leafListIter = leaves.begin();

            leaves.push_front( node -> ne );
            node -> ne -> leafListIter = leaves.begin();

            leaves.push_front( node -> sw );
            node -> sw -> leafListIter = leaves.begin();

            leaves.push_front( node -> se );
            node -> se -> leafListIter = leaves.begin();

            workQueue.push_back( node -> nw );
            workQueue.push_back( node -> ne );
            workQueue.push_back( node -> sw );
            workQueue.push_back( node -> se );

            addNeighborsThatNeedToBeSplit( workQueue, node );
        }
    }

}

void addNeighborsThatNeedToBeSplit( std::list< QuadTreeNodeStruct *> &workQueue,
                                    QuadTreeNodeStruct *node )
{
    if ( !node )
        return;

    AABB2DType AABB = node -> state.domain;
    RealType width = AABB[ 1 ].x - AABB[ 0 ].x;
    RealType height = AABB[ 1 ].y - AABB[ 0 ].y;

    QuadTreeNodeStruct *northern = findNorthernNeighbor( node );
    QuadTreeNodeStruct *southern = findSouthernNeighbor( node );
    QuadTreeNodeStruct *eastern = findEasternNeighbor( node );
    QuadTreeNodeStruct *western = findWesternNeighbor( node );

    if ( northern && isLeaf( northern ) && ( northern -> state.domain[ 1 ].x - northern -> state.domain[ 0 ].x ) > width )
        workQueue.push_back( northern );

    if ( southern && isLeaf( southern ) && ( southern -> state.domain[ 1 ].x - southern -> state.domain[ 0 ].x ) > width )
        workQueue.push_back( southern );

    if ( eastern && isLeaf( eastern ) && ( eastern -> state.domain[ 1 ].y - eastern -> state.domain[ 0 ].y ) > height )
        workQueue.push_back( eastern );

    if ( western && isLeaf( western ) && ( western -> state.domain[ 1 ].y - western -> state.domain[ 0 ].y ) > height )
        workQueue.push_back( western );
}

void leafQuery( const AABB2DType &AABB, QuadTreeNodeStruct *node, std::vector< QuadTreeNodeStruct * > &leaves )
{
    if ( !node )
        return;
    if ( !AABB2DIntersection( AABB, node -> state.domain ) )
        return;
    if ( isLeaf( node ) ) {
        leaves.push_back( node );
        return;
    }
    leafQuery( AABB, node -> ne, leaves );
    leafQuery( AABB, node -> nw, leaves );
    leafQuery( AABB, node -> se, leaves );
    leafQuery( AABB, node -> sw, leaves );
}

int findDepth( QuadTreeNodeStruct *node )
{
    int depth = -1;
    if ( !node )
        return depth;
    while ( node ) {
        node = node -> parent;
        depth++;
    }
    return depth;
}

void clearInfluenceNetwork( QuadTreeNodeStruct *root )
{
    if ( !root )
        return;
    root -> influenceeNodes.clear();
    root -> influencerNodes.clear();
    clearInfluenceNetwork( root -> ne );
    clearInfluenceNetwork( root -> nw );
    clearInfluenceNetwork( root -> se );
    clearInfluenceNetwork( root -> sw );
}
