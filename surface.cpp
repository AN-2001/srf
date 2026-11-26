#include "surface.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include <algorithm>

static constexpr bool isInside( QuadTreeNodeStruct *node, const Point2DType &point )
{
    if ( !node )
        return false; 
    return AABB2DPointInside( node -> state.domain, point );
}

static constexpr RealType evalQuadTree( QuadTreeNodeStruct *root, const Point2DType &point )
{
    RealType val = 0.0;
    if ( !isInside( root, point ) )
        return val;
    do {
        /* Subtle bug here, this assumes that the support of each function is confined within the AABB. */
        /* To fix this, we need to do the following:                                                    */
        /* Once a basis function changes( once a node changes ) we calculate its support circle:        */
        /* we'll take the circle centered around mu with radius 3 * sigma, this should capture most of  */
        /* the Gaussian's support.                                                                      */
        /* We then find the AABB of that circle, and then do a range query over the quad tree, we get a */
        /* bunch of nodes, for each one of those node we store the original node's pointer and use that */
        /* to capture its influence as we descend down the tree.                                        */
        val += root -> state.coefficient * computeGaussian( point, root -> state.mu, root -> state.sigma );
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

static constexpr QuadTreeNodeStruct* buildQuadTreeNode( std::list< QuadTreeNodeStruct *> &list,
                                                        const AABB2DType &domain )
{
    QuadTreeNodeStruct *ret = nullptr;

    ret = new QuadTreeNodeStruct();
    ret -> state.domain = domain;
    ret -> ne = ret -> nw = ret -> se = ret -> sw = nullptr;
    list.push_front( ret );
    ret -> listIter = list.begin();

    auto loc = domain[ 0 ] + ( domain[ 1 ] - domain[ 0 ] ) * 0.5;

    ret -> state.mu = loc;
    ret -> state.sigma = std::min( domain[ 1 ].x - domain[ 0 ].x, domain[ 1 ].y - domain[ 0 ].y ) / 3.0;
    ret -> state.coefficient = ( std::rand() % 100 / 100.0 ) * 0.25;

    return ret;
}

static constexpr QuadTreeNodeStruct *buildQuadTreeToDepth( std::list< QuadTreeNodeStruct *> &list,
                                                           const Curve2DQueriesClass &curveQuery,
                                                           const AABB2DType &AABB,
                                                           std::size_t depth )
{
    static bool split = false;
    if ( depth == 0 )
        return nullptr;

    QuadTreeNodeStruct *root = buildQuadTreeNode( list, AABB );
    Point2DType mid = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5;

    AABB2DType nw{ AABB[ 0 ], mid };
    AABB2DType ne{ { { mid.x, AABB[ 0 ].y }, { AABB[ 1 ].x, mid.y } } };
    AABB2DType sw{ { { AABB[ 0 ].x, mid.y }, { mid.x, AABB[ 1 ].y } } };
    AABB2DType se{ mid, AABB[ 1 ] };

    bool a0Inside = curveQuery.isInside( AABB[ 0 ] );
    bool a1Inside = curveQuery.isInside( AABB[ 1 ] );
    bool a2Inside = curveQuery.isInside( { AABB[ 0 ].x, AABB[ 1 ].y }  );
    bool a3Inside = curveQuery.isInside( { AABB[ 1 ].x, AABB[ 0 ].y } );

    if ( !a0Inside && !a1Inside && !a2Inside && !a3Inside && split ) 
        return root;

    if ( !a0Inside || !a1Inside || !a2Inside || !a3Inside ) {
        root -> nw = buildQuadTreeToDepth( list, curveQuery, nw, depth - 1 );
        root -> ne = buildQuadTreeToDepth( list, curveQuery, ne, depth - 1 );
        root -> sw = buildQuadTreeToDepth( list, curveQuery, sw, depth - 1 );
        root -> se = buildQuadTreeToDepth( list, curveQuery, se, depth - 1 );
        split = true;
    }
    return root;
}

void SurfaceClass::buildDownToDepth( std::size_t depth )
{
    treeRoot = buildQuadTreeToDepth( nodeList, curveQuery,
                                     curveQuery.AABB, depth );
}

RealType SurfaceClass::operator()( const Point2DType &point )
{
    RealType funcVal = evalQuadTree( treeRoot, point );
    RealType dist = curveQuery.approxDistToBoundary( point );
    RealType fallOff = 1.0 - computeGaussian( dist, 0.0, 0.05 );
    RealType baseline = curveQuery.approxHeightOnClosestBoundary( point );
    return funcVal * fallOff + baseline * ( 1 - fallOff );
}
