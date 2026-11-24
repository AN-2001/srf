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
    struct StateComponentStruct state;
    QuadTreeNodeStruct *ne, *nw, *sw, *se;
    QuadTreeListIter listIter;
};

struct SurfaceClass {
    private:
        Curve2DQueriesClass curveQuery;
        QuadTreeNodeStruct *treeRoot;
        std::list< QuadTreeNodeStruct * > nodeList;

    void buildDownToDepth( std::size_t depth );

    public:
    SurfaceClass( const Curve2DQueriesClass &curveQuery ) :
        curveQuery( curveQuery ), 
        treeRoot( nullptr ),
        nodeList() {
            buildDownToDepth( 8 );
    }

    ~SurfaceClass()
    {
        /* The list owns the memory! */
        for ( auto *iter : nodeList )
            delete iter;
    }

    RealType operator()( const Point2DType &point );
    void render( auto ppmView, auto &trans )
    {
        for ( const auto &iter : nodeList ) {
            Point3DType p0, p1, p2, p3;
            auto &domain = iter -> state.domain;


            // bool mInside = curveQuery.isInside( ( domain[ 0 ] + domain[ 1 ] ) * 0.5 );
            // bool a0Inside = curveQuery.isInside( domain[ 0 ] );
            // bool a1Inside = curveQuery.isInside( domain[ 1 ] );
            // bool a2Inside = curveQuery.isInside( { domain[ 0 ].x, domain[ 1 ].y }  );
            // bool a3Inside = curveQuery.isInside( { domain[ 1 ].x, domain[ 0 ].y } );

            // if ( !mInside || !a0Inside || !a1Inside || !a2Inside || !a3Inside )
            //     continue;
            
            p0 = Point3DType( domain[ 1 ].x, domain[ 1 ].y, -0.5 );
            p1 = Point3DType( domain[ 1 ].x, domain[ 0 ].y, -0.5 );
            p2 = Point3DType( domain[ 0 ].x, domain[ 0 ].y, -0.5 );
            p3 = Point3DType( domain[ 0 ].x, domain[ 1 ].y, -0.5 );

            p0 = trans * p0;
            p1 = trans * p1;
            p2 = trans * p2;
            p3 = trans * p3;

            RenderTriangleStruct tri0{
                .vertices = { p0, p1, p2 },
                .cols = { 0.2, 0.2, 0.2 } };

            RenderTriangleStruct tri1{
                .vertices = { p2, p3, p0 },
                .cols = { 0.2, 0.2, 0.2 } };

            drawTriangle( tri0, ppmView, 0.5, false );
            drawTriangle( tri1, ppmView, 0.5, false );
        }

    }


};
