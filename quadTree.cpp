#include "quadTree.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <cassert>
#include <vector>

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
static void leafQuery( const AABB2DType &AABB, QuadTreeNodeStruct *node, std::vector< QuadTreeNodeStruct *> &leaves );

void QuadTree::buildDownToDepth( int depth )
{
    treeRoot = buildQuadTreeToDepth( nullptr, nodeVector, leafList, curveQuery,
                                     curveQuery.AABB, depth );
    balanceTree( nodeVector, leafList );
}

std::vector< QuadTreeNodeStruct * > QuadTree::leafQuery( const AABB2DType &AABB ) const
{
    std::vector< QuadTreeNodeStruct * > leaves;
    ::leafQuery( AABB, treeRoot, leaves );
    return leaves;
}

constexpr QuadTreeNodeStruct* buildQuadTreeNode( QuadTreeNodeStruct *parent,
                                                 std::vector< QuadTreeNodeStruct *> &vector,
                                                 const AABB2DType &domain )
{
    QuadTreeNodeStruct *ret = nullptr;

    ret = new QuadTreeNodeStruct();
    ret -> domain = domain;
    ret -> parent = parent;
    ret -> ne = ret -> nw = ret -> se = ret -> sw = nullptr;

    vector.push_back( ret );
    return ret;
}

void splitNode( std::vector< QuadTreeNodeStruct *> &nodeVector,
                std::list< QuadTreeNodeStruct *> &leafList,
                QuadTreeNodeStruct *node )
{
    if ( !node )
        return;

    AABB2DType &AABB = node -> domain;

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

    AABB2DType AABB = node -> domain;
    RealType width = AABB[ 1 ].x - AABB[ 0 ].x;
    RealType height = AABB[ 1 ].y - AABB[ 0 ].y;

    QuadTreeNodeStruct *northern = findNorthernNeighbor( node );
    QuadTreeNodeStruct *southern = findSouthernNeighbor( node );
    QuadTreeNodeStruct *eastern = findEasternNeighbor( node );
    QuadTreeNodeStruct *western = findWesternNeighbor( node );

    if ( northern && isLeaf( northern ) && ( northern -> domain[ 1 ].x - northern -> domain[ 0 ].x ) > width )
        workQueue.push_back( northern );

    if ( southern && isLeaf( southern ) && ( southern -> domain[ 1 ].x - southern -> domain[ 0 ].x ) > width )
        workQueue.push_back( southern );

    if ( eastern && isLeaf( eastern ) && ( eastern -> domain[ 1 ].y - eastern -> domain[ 0 ].y ) > height )
        workQueue.push_back( eastern );

    if ( western && isLeaf( western ) && ( western -> domain[ 1 ].y - western -> domain[ 0 ].y ) > height )
        workQueue.push_back( western );
}

void leafQuery( const AABB2DType &AABB, QuadTreeNodeStruct *node, std::vector< QuadTreeNodeStruct * > &leaves )
{
    if ( !node )
        return;
    if ( !AABB2DIntersection( AABB, node -> domain ) )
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
