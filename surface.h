/******************************************************************************\
*  surface.h                                                                   *
*                                                                              *
*  This file implements the surface representation, the state is optimized     *
*  for simulated annealing hot loops.                                          *
*                                                                              *
*              Written by A.N.                                  12-05-2026     *
*                                                                              *
\******************************************************************************/

#pragma once


/* Our Markov Chain state is represented by a 3XN matrix, each column is:     */
/* ( coefficient, mean, standard deviation )                                  */
/* Each column represents one basis function in our sum.                      */
/* To speed calculations up a "circle of influence" is used, right now it's   */
/* set to 3sigma away from the mean, everything outside of that range is tru- */
/* ncated.                                                                    */
/* The surface supplies two sampling mode:                                    */
/* Naive: given a point simply add up the functions with truncation.          */
/* Annealing Optimized: This mode assumes that we're running simulated annea- */
/* ling on a fixed set of points. As such an underlying point BVH is used to  */
/* find the relevant points when updating a function, their values are compu- */
/* ed using multi-threading, and they're cached for integration.              */

#include "defs.h"
#include "geom.h"
#include "quadratureUnits.h"
#include "pointBvh.h"
#include "random.h"
#include <cstdio>
#include "quadTree.h"
#include "threadPool.h"

struct SurfaceEvalStruct {
    RealType val;
    Vector2DType grad;
    HessianType hessian;
};

struct MarkovStateComponent {

    /* The domain for mu, also sets the scale for sigma. */
    AABB2DType domain;
    RealType coefficient;
    Point2DType mu;
    RealType sigma;
    CircleType influence;

    void updateInfluence()
    {
        RealType absCoeff = std::abs( coefficient );
        RealType radius;
        if ( absCoeff < EPS )
            radius = EPS; /* If it's 0 then we might as well not count it in! */
        else {
            radius = -2 * sigma * std::log( INFLUENCE_EPS / absCoeff );
            radius = std::sqrt( radius );
        }

        this -> influence = CircleType( this -> mu, radius );
    }

    inline SurfaceEvalStruct operator()( Point2DType p ) const
    {
        SurfaceEvalStruct ret{ 0.0, { 0.0, 0.0 }, { { { 0.0, 0.0 }, { 0.0, 0.0 } } } };
        if ( !Point2DInCircle( p, influence ) )
            return ret;
        ret.val = coefficient * computeGaussian( p, mu, sigma );
        ret.grad = coefficient * computeGaussianGrad( p, mu, sigma );
        ret.hessian = coefficient * computeGaussianHessian( p, mu, sigma );
        return ret;
    }
};

static_assert(std::is_aggregate_v<MarkovStateComponent>);
static_assert(std::is_trivially_default_constructible_v<MarkovStateComponent>);
static_assert(std::is_trivially_copy_constructible_v<MarkovStateComponent>);
static_assert(std::is_trivially_destructible_v<MarkovStateComponent>);

class SurfaceClass {
    RNGClass &rng;
    std::vector< MarkovStateComponent > states;
    std::span< QuadraturePointStruct > points;
    PointBVH bvh;
    ThreadPool< NUM_THREADS > &threadPool;

    public:
        SurfaceClass( RNGClass &rng,
                      std::span< QuadraturePointStruct > points,
                      const QuadTree &quadTree,
                      ThreadPool< NUM_THREADS > &pool ) :
            rng( rng ),
            points( points ),
            bvh( points ),
            threadPool( pool )
        {
            for ( const auto &node : quadTree ) {
                states.push_back( { .domain = node -> domain } );

                /* Small epsilon correction to handle some numerical issues. */
                states.back().domain[ 0 ].x -= EPS;
                states.back().domain[ 0 ].y -= EPS;

                states.back().domain[ 1 ].x += EPS;
                states.back().domain[ 1 ].y += EPS;

            }
        }

        inline SurfaceEvalStruct operator()( Point2DType p )
        {
            SurfaceEvalStruct ret{ 0.0, { 0.0, 0.0 }, {{ { 0.0, 0.0 }, { 0.0, 0.0 } }} };
            for ( const auto &s : states ) {
                const auto &v = s( p );
                ret.val += v.val;
                ret.grad = ret.grad + v.grad;
                ret.hessian = ret.hessian + v.hessian;
            }
            return ret;
        }

        inline MarkovStateComponent &uniformComponentSample()
        {
            return states[ rng.uniformIntegerSample( states.size() ) ];
        }

        inline void scramble()
        {
            for ( auto &state : states )
            {
                auto vec = rng.uniformUnitSquareSampler();
                RealType area = ( state.domain[ 1 ].x - state.domain[ 0 ].x ) * 
                                ( state.domain[ 1 ].y - state.domain[ 0 ].y );
                state.coefficient = ( rng.uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                state.sigma = std::sqrt( area );
                state.mu =
                    Point2DType( state.domain[ 0 ].x + vec.x * ( state.domain[ 1 ].x - state.domain[ 0 ].x  ),
                                 state.domain[ 0 ].y + vec.y * ( state.domain[ 1 ].y - state.domain[ 0 ].y  ) );
                state.updateInfluence();
            }
            flush();
        }

        /* Commit a proposal! */
        void commit( MarkovStateComponent &component, MarkovStateComponent proposal );

        /* This shouldn't be called often, it's the initial global evaluation ot initialize the cache inside the integration points. */
        void flush();

        void printStates()
        {
            for ( auto &state : states )
                std::fprintf( stderr, "state: c = %f, mu = ( %f, %f ), sigma = %f\n", state.coefficient, state.mu.x, state.mu.y, state.sigma );
        }
};
