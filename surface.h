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
#include "random.h"
#include "render.h"
#include <list>
#include <utility>
#include <vector>

struct QuadTreeNodeStruct;

using QuadTreeListIter = std::list< QuadTreeNodeStruct * >::iterator;
using InfluenceeData = std::pair< QuadTreeNodeStruct *, QuadTreeListIter >;

struct StateComponentStruct {
    AABB2DType domain{ { { 0.0, 0.0 }, { 0.0, 0.0 } } };
    RealType coefficient = 0.0;
    Point2DType mu{ 0.0, 0.0 };
    RealType sigma = 0.0;
};

/* Inspired by the Quad Tree presented in De Berg et al                       */
struct QuadTreeNodeStruct {
    StateComponentStruct state;
    QuadTreeNodeStruct *parent, *ne, *nw, *sw, *se;
    QuadTreeListIter listIter, leafListIter;
    std::list< QuadTreeNodeStruct * > influencerNodes; /* Nodes that affect this node.                    */
    std::vector< InfluenceeData > influenceeNodes; /* Stores nodes that are affected by this node, and a list iterator to make deletion faster. */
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
        std::list< QuadTreeNodeStruct * > leafList;
        RealType blendingRadius;

        void buildDownToDepth( int depth );

        static constexpr int QUADRATURE_WIDTH = 2;
        static constexpr int QUADRATURE_HEIGHT = 2;

    public:
        SurfaceClass() :
            curveQuery{},
            treeRoot( nullptr ),
            nodeList(),
            leafList(),
            blendingRadius( 0.0 )
            {}

        SurfaceClass( const Curve2DQueriesClass &curveQuery, int maxDepth, RealType blendingRadius ) :
            curveQuery( curveQuery ), 
            treeRoot( nullptr ),
            nodeList(),
            leafList(),
            blendingRadius( blendingRadius ) 
    {
        buildDownToDepth( maxDepth );
    }

        SurfaceClass( const SurfaceClass &other ) = delete;
        SurfaceClass &operator=( const SurfaceClass &other ) = delete;

        SurfaceClass( SurfaceClass &&other ) :
            curveQuery( std::move( other.curveQuery ) ),
            treeRoot( std::exchange( other.treeRoot, nullptr ) ),
            nodeList( std::move( other.nodeList ) ),
            leafList( std::move( other.leafList ) ),
            blendingRadius( other.blendingRadius )
    {}

        SurfaceClass &operator=( SurfaceClass &&other )
        {
            if ( this == &other )
                return *this;
            curveQuery = std::move( other.curveQuery );
            treeRoot = std::exchange( other.treeRoot, nullptr );
            nodeList = std::move( other.nodeList );
            leafList = std::move( other.leafList );
            blendingRadius = other.blendingRadius;
            return *this;
        }

        ~SurfaceClass()
        {
            /* The list owns the memory! */
            for ( auto *iter : nodeList )
                delete iter;
        }

        std::vector< QuadTreeNodeStruct * > leafQuery( const AABB2DType &AABB ) const;

        inline QuadTreeNodeStruct *getRandomNode()
        {
            std::size_t r = uniformIntegerSample( nodeList.size() );
            return *std::next( nodeList.begin(), r );
        }

        void recomputeInfluence( QuadTreeNodeStruct *node );
        void recomputeInfluenceNetwork();

        /* Excluded eval operator, useful for simulated annealing as it helps us not recompute the influence too early! */
        SurfaceEvalStruct operator()( const Point2DType &point, const QuadTreeNodeStruct *excluded = nullptr ) const;
        SurfaceEvalStruct evalSingleState( const StateComponentStruct &state, const Point2DType &point ) const;

        void render( auto ppmView, auto &trans )
        {
            for ( const auto &iter : leafList ) {
                auto &domain = iter -> state.domain;

                std::array< Point2DType, 4 > corners = {
                    domain[ 0 ],
                    { domain[ 1 ].x, domain[ 0 ].y },
                    domain[ 1 ],
                    { domain[ 0 ].x, domain[ 1 ].y }
                };

                if ( !curveQuery.isInside( corners[ 0 ] ) &&
                     !curveQuery.isInside( corners[ 1 ] ) &&
                     !curveQuery.isInside( corners[ 2 ] ) &&
                     !curveQuery.isInside( corners[ 3 ] ) )
                    continue;

                Quad3DType quad = trans * AABB2DToQuad( domain, 1.0 );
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

        class ConstIterator {
            private:
                std::list<QuadTreeNodeStruct*>::const_iterator iter;

            public:
                using iterator_category = std::forward_iterator_tag;
                using value_type = QuadTreeNodeStruct*;
                using difference_type = std::ptrdiff_t;
                using pointer = QuadTreeNodeStruct* const*;
                using reference = QuadTreeNodeStruct* const&;

                ConstIterator(std::list<QuadTreeNodeStruct*>::const_iterator iter)
                    : iter(iter) {}

                reference operator*() const { return *iter; }
                pointer operator->() const { return &(*iter); }

                ConstIterator& operator++()
                {
                    ++iter;
                    return *this;
                }

                ConstIterator operator++(int)
                {
                    ConstIterator temp = *this;
                    ++(*this);
                    return temp;
                }

                bool operator==(const ConstIterator& other) const
                {
                    return iter == other.iter;
                }

                bool operator!=(const ConstIterator& other) const
                {
                    return !(*this == other);
                }
        };

        ConstIterator begin() const { return ConstIterator(nodeList.begin()); }
        ConstIterator end() const { return ConstIterator(nodeList.end()); }


        class Iterator {
            private:
                std::list<QuadTreeNodeStruct*>::iterator iter;

            public:
                using iterator_category = std::forward_iterator_tag;
                using value_type = QuadTreeNodeStruct*;
                using difference_type = std::ptrdiff_t;
                using pointer = QuadTreeNodeStruct**;
                using reference = QuadTreeNodeStruct*&;

                Iterator(std::list<QuadTreeNodeStruct*>::iterator iter)
                    : iter(iter) {}

                reference operator*() const { return *iter; }
                pointer operator->() const { return &(*iter); }

                Iterator& operator++()
                {
                    ++iter;
                    return *this;
                }

                Iterator operator++(int)
                {
                    Iterator temp = *this;
                    ++(*this);
                    return temp;
                }

                bool operator==(const Iterator& other) const
                {
                    return iter == other.iter;
                }

                bool operator!=(const Iterator& other) const
                {
                    return !(*this == other);
                }
        };

        Iterator begin() { return Iterator(nodeList.begin()); }
        Iterator end()   { return Iterator(nodeList.end()); }

    private:
        inline RealType integrate( const AABB2DType& domain )
        {
            RealType result = 0.0;

            for (int i = 0; i < QUADRATURE_WIDTH; ++i) {
                for (int j = 0; j < QUADRATURE_HEIGHT; ++j) {
                    RealType u0 = RealType( i ) / QUADRATURE_WIDTH;
                    RealType v0 = RealType( j ) / QUADRATURE_HEIGHT;

                    RealType u1 = RealType( i + 1 ) / QUADRATURE_WIDTH;
                    RealType v1 = RealType( j + 1 ) / QUADRATURE_HEIGHT;

                    Point2DType p0(
                            domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u0,
                            domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v0 );

                    Point2DType p1(
                            domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u1,
                            domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v1 );
                    Point2DType c = p0 + ( p1 - p0 ) * 0.5;


                    auto eval = (*this)( c );
                    RealType area = ( p1.x - p0.x ) * ( p1.y - p0.y );
                    RealType v = std::sqrt( 1 + vector2DdotProduct( eval.gradient, eval.gradient ) );
                    result += v * area;
                }
            }

            return result;

        }

    public:

        inline RealType integrateDiff( const AABB2DType& domain, QuadTreeNodeStruct *node, StateComponentStruct &proposal )
        {

            RealType result = 0.0;

            for (int i = 0; i < QUADRATURE_WIDTH; ++i) {
                for (int j = 0; j < QUADRATURE_HEIGHT; ++j) {
                    RealType u0 = RealType( i ) / QUADRATURE_WIDTH;
                    RealType v0 = RealType( j ) / QUADRATURE_HEIGHT;

                    RealType u1 = RealType( i + 1 ) / QUADRATURE_WIDTH;
                    RealType v1 = RealType( j + 1 ) / QUADRATURE_HEIGHT;

                    Point2DType p0(
                            domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u0,
                            domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v0 );

                    Point2DType p1(
                            domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u1,
                            domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v1 );
                    Point2DType c = p0 + ( p1 - p0 ) * 0.5;


                    auto baseline = (*this)( c, node );
                    auto eval0 = evalSingleState( node -> state, c );
                    auto eval1 = evalSingleState( proposal, c );

                    Vector2DType g0 = baseline.gradient + eval0.gradient;
                    Vector2DType g1 = baseline.gradient + eval1.gradient;

                    RealType area = ( p1.x - p0.x ) * ( p1.y - p0.y );
                    RealType val0 = std::sqrt( 1 + vector2DdotProduct( g0, g0 ) );
                    RealType val1 = std::sqrt( 1 + vector2DdotProduct( g1, g1 ) );

                    result += ( val1 - val0 ) * area;
                }
            }

            return result;

        }


        inline RealType computeIntegral()
        {
            RealType res = 0.0;

            for ( const auto &n : leafList ) {
                AABB2DType &domain = n -> state.domain;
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

                res += integrate( domain );
            }

            return res;
        }

        auto getLeaves() const 
        {
            return leafList;
        }

        void printStates()
        {
            for ( auto &n : *this ) {
                AABB2DType &domain = n -> state.domain;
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
                std::fprintf( stderr, "State: c = %f , mu = ( %f, %f ), sigma = %f\n", n -> state.coefficient, n -> state.mu.x, n -> state.mu.y, n -> state.sigma );
            }
        }

};
