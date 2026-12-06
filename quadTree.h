/******************************************************************************\
*  quadTree.h                                                                  *
*  This file represents a quadTree, it's used to extract the domains for our   *
*  Markov components.                                                          *
*                                                                              *
*              Written by A.N.                                  11-23-2026     *
*                                                updated on 12-06-2026         *
*                                                                              *
\******************************************************************************/

#pragma once

#include "curve.h"
#include "geom.h"
#include "random.h"
#include "render.h"
#include <list>
#include <utility>
#include <vector>

struct QuadTreeNodeStruct;

using QuadTreeListIter = std::list< QuadTreeNodeStruct * >::iterator;

/* Inspired by the Quad Tree presented in De Berg et al                       */
struct QuadTreeNodeStruct {
    AABB2DType domain;
    QuadTreeNodeStruct *parent, *ne, *nw, *sw, *se;
    QuadTreeListIter leafListIter;
};

struct QuadTree {
    private:
        Curve2DQueriesClass curveQuery;
        QuadTreeNodeStruct *treeRoot;
        std::vector< QuadTreeNodeStruct * > nodeVector;
        std::list< QuadTreeNodeStruct * > leafList;

        void buildDownToDepth( int depth );

    public:
        QuadTree() :
            curveQuery{},
            treeRoot( nullptr ),
            nodeVector(),
            leafList()
            {}

        QuadTree( const Curve2DQueriesClass &curveQuery, int maxDepth ) :
            curveQuery( curveQuery ), 
            treeRoot( nullptr ),
            nodeVector(),
            leafList()
    {
        buildDownToDepth( maxDepth );
    }

        QuadTree( const SurfaceClass &other ) = delete;
        QuadTree &operator=( const SurfaceClass &other ) = delete;

        QuadTree( QuadTree &&other ) :
            curveQuery( std::move( other.curveQuery ) ),
            treeRoot( std::exchange( other.treeRoot, nullptr ) ),
            nodeVector( std::move( other.nodeVector ) ),
            leafList( std::move( other.leafList ) )
    {}

        QuadTree &operator=( QuadTree &&other )
        {
            if ( this == &other )
                return *this;
            curveQuery = std::move( other.curveQuery );
            treeRoot = std::exchange( other.treeRoot, nullptr );
            nodeVector = std::move( other.nodeVector );
            leafList = std::move( other.leafList );
            return *this;
        }

        ~QuadTree()
        {
            /* The list owns the memory! */
            for ( auto *iter : nodeVector )
                delete iter;
        }

        std::vector< QuadTreeNodeStruct * > leafQuery( const AABB2DType &AABB ) const;

        inline QuadTreeNodeStruct *getRandomNode()
        {
            std::size_t r = uniformIntegerSample( nodeVector.size() );
            return nodeVector[ r ];
        }

        void render( auto ppmView, auto &trans )
        {
            for ( const auto &iter : leafList ) {
                auto &domain = iter -> domain;
                Quad3DType quad = trans * AABB2DToQuad( domain, 1000.0 );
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
                std::vector<QuadTreeNodeStruct*>::const_iterator iter;

            public:
                using iterator_category = std::forward_iterator_tag;
                using value_type = QuadTreeNodeStruct*;
                using difference_type = std::ptrdiff_t;
                using pointer = QuadTreeNodeStruct* const*;
                using reference = QuadTreeNodeStruct* const&;

                ConstIterator(std::vector<QuadTreeNodeStruct*>::const_iterator iter)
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

        ConstIterator begin() const { return ConstIterator(nodeVector.begin()); }
        ConstIterator end() const { return ConstIterator(nodeVector.end()); }


        class Iterator {
            private:
                std::vector<QuadTreeNodeStruct*>::iterator iter;

            public:
                using iterator_category = std::forward_iterator_tag;
                using value_type = QuadTreeNodeStruct*;
                using difference_type = std::ptrdiff_t;
                using pointer = QuadTreeNodeStruct**;
                using reference = QuadTreeNodeStruct*&;

                Iterator(std::vector<QuadTreeNodeStruct*>::iterator iter)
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

        Iterator begin() { return Iterator(nodeVector.begin()); }
        Iterator end()   { return Iterator(nodeVector.end()); }

        auto getLeaves() const 
        {
            return leafList;
        }
};
