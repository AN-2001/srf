/******************************************************************************\
*  surface.h                                                                   *
*                                                                              *
*  This file implements our surface representation which is based on           *
*  hierarchical basis functions. The main data-structure is a Quad-Tree.       *
*                                                                              *
*              Written by A.N.                                  11-23-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

/* Our Markov Chain state is represented by a 4XN matrix, each column is:     */
/* ( domain, coefficient, mean, standard deviation )                          */
/* Each column represents one basis function in our sum.                      */
/* Domains are hierarchical so that the optimizer can control fine and coarse */
/* grained details.                                                           */
/* Each domain is a node in a quad tree, for now the quad-tree is supplied    */
/* beforehand.                                                                */
/* To be able to perform a state transition in our Markov Chain, we need to   */
/* be able to uniformly select nodes in the quad-tree. For that end we'll     */
/* tie our quad-tree nodes to nodes in a linked list, this way we have a      */
/* relatively quick and easy way to just pick an index and then traverse to   */
/* it in the list. The list nodes point to the tree nodes, and the tree nodes */
/* point to the list node. This way when tree nodes get deleted/added in the  */
/* future, we can easily modify our list. Memory ownership is in the list     */
/* though, as the quad-tree only provides structure.                          */
/* Later we'll want to uniformly sample leaves(for purposes of changing topo- */
/* logy ) in that case our transition probabilities will stop being symmetric */
/* but that's okay we can still easily calculate transition probabilities by  */
/* using the leaf count.                                                      */

#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "render.h"
#include <list>
#include <utility>
#include <vector>

struct QuadTreeNodeStruct;

using QuadTreeListIter = std::list< QuadTreeNodeStruct * >::iterator;

struct StateComponentStruct {
    AABB2DType domain{ { { 0.0, 0.0 }, { 0.0, 0.0 } } };
    RealType coefficient = 0.0;
    Point2DType mu{ 0.0, 0.0 };
    RealType sigma = 0.0;
};

/* Inspired by the Quad Tree presented in De Berg et al                       */
struct QuadTreeNodeStruct {
    StateComponentStruct state;
    QuadTreeNodeStruct *ne, *nw, *sw, *se;
    QuadTreeListIter listIter;
    std::vector< QuadTreeNodeStruct * > influencerNodes; /* Nodes that affect this node.                    */
};

struct SurfaceEvalStruct {
    RealType value;
    Vector2DType gradient;
};

struct SurfaceClass {
    private:
        Curve2DQueriesClass curveQuery;
        QuadTreeNodeStruct *treeRoot;
        std::list< QuadTreeNodeStruct * > nodeList;

    void buildDownToDepth( std::size_t depth );

    public:
    SurfaceClass() :
        curveQuery{},
        treeRoot( nullptr ),
        nodeList()
    {}

    SurfaceClass( const Curve2DQueriesClass &curveQuery ) :
        curveQuery( curveQuery ), 
        treeRoot( nullptr ),
        nodeList() {
            buildDownToDepth( 10 );
    }

    SurfaceClass( const SurfaceClass &other ) = delete;
    SurfaceClass &operator=( const SurfaceClass &other ) = delete;

    SurfaceClass( SurfaceClass &&other ) :
        curveQuery( std::move( other.curveQuery ) ),
        treeRoot( std::exchange( other.treeRoot, nullptr ) ),
        nodeList( std::move( other.nodeList ) )
    {}

    SurfaceClass &operator=( SurfaceClass &&other )
    {
        if ( this == &other )
            return *this;
        curveQuery = std::move( other.curveQuery );
        treeRoot = std::exchange( other.treeRoot, nullptr );
        nodeList = std::move( other.nodeList );
        return *this;
    }

    ~SurfaceClass()
    {
        /* The list owns the memory! */
        for ( auto *iter : nodeList )
            delete iter;
    }

    SurfaceEvalStruct operator()( const Point2DType &point );
    void render( auto ppmView, auto &trans )
    {
        for ( const auto &iter : nodeList ) {
            auto &domain = iter -> state.domain;

            std::array< Point2DType, 4 > corners = {
                domain[ 0 ],
                { domain[ 1 ].x, domain[ 0 ].y },
                domain[ 1 ],
                { domain[ 0 ].x, domain[ 1 ].y }
            };

            if ( !curveQuery.isInside( corners[ 0 ] ) ||
                 !curveQuery.isInside( corners[ 1 ] ) ||
                 !curveQuery.isInside( corners[ 2 ] ) ||
                 !curveQuery.isInside( corners[ 3 ] ) )
                 continue;

            Quad3DType quad = trans * AABB2DToQuad( domain, -0.5 );
            RenderQuadStruct q{ 
                .vertices = { quad.topLeft + quad.v1 + quad.v2,
                              quad.topLeft + quad.v1, 
                              quad.topLeft,
                              quad.topLeft + quad.v2 },
                .cols = { 0.0, 0.0, 0.0, 0.0 }
            };
            drawQuad( q, ppmView, 1.0, false );
        }

    }

};
