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
#include <stack>

struct SurfaceEvalStruct {
    RealType val;
    Vector2DType grad;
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
        this -> influence = CircleType( this -> mu, this -> sigma * INFLUENCE_RADIUS );
    }

    inline SurfaceEvalStruct operator()( Point2DType p ) const
    {
        SurfaceEvalStruct ret{ 0.0, { 0.0, 0.0 } };
        if ( !Point2DInCircle( p, influence ) )
            return ret;
        ret.val = coefficient * computeGaussian( p, mu, sigma );
        ret.grad = coefficient * computeGaussianGrad( p, mu, sigma );
        return ret;
    }
};

static_assert(std::is_aggregate_v<MarkovStateComponent>);
static_assert(std::is_trivially_default_constructible_v<MarkovStateComponent>);
static_assert(std::is_trivially_copy_constructible_v<MarkovStateComponent>);
static_assert(std::is_trivially_destructible_v<MarkovStateComponent>);

class SurfaceClass {
    struct HistoryStruct {
        enum {
            stateChange,
            pointChange,
        } type;

        union {
            struct {
                int pointIndex;
                RealType S, Sx, Sy;
            };
            struct {
                MarkovStateComponent *ptr;
                MarkovStateComponent prevValue;
            };
        };
    };

    std::vector< MarkovStateComponent > states;
    std::span< QuadraturePointStruct > points;
    PointBVH bvh;
    std::stack< HistoryStruct > transactionLog;

    public:
        SurfaceClass( std::span< QuadraturePointStruct > points ) :
            states( 16 ),
            points( points ),
            bvh( points )
        {}

        inline SurfaceEvalStruct operator()( Point2DType p )
        {
            SurfaceEvalStruct ret{ 0.0, { 0.0, 0.0 } };
            for ( const auto &s : states ) {
                const auto &v = s( p );
                ret.val += v.val;
                ret.grad = ret.grad + v.grad;
            }
            return ret;
        }

        inline MarkovStateComponent &uniformComponentSample()
        {
            return states[ uniformIntegerSample( states.size() ) ];
        }

        inline void scramble()
        {
            for ( auto &state : states )
            {
                auto vec = uniformUnitSquareSampler();
                state.domain = AABB2DType{ { { 0.0, 0.0 }, { 1.0, 1.0 } } };
                state.coefficient = ( uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                state.sigma = uniformUnitIntervalSampler() * 2.0 + 1.0;
                state.mu = Point2DType( vec.x, vec.y );
                state.updateInfluence();
            }
            flush();
        }

        void propose( MarkovStateComponent &component, MarkovStateComponent proposal );

        void commit();
        void discard();

        /* This shouldn't be called often, it's the initial global evaluation ot initialize the cache inside the integration points. */
        void flush();

        void printStates()
        {
            for ( auto &state : states )
                std::fprintf( stderr, "state: c = %f, mu = ( %f, %f ), sigma = %f\n", state.coefficient, state.mu.x, state.mu.y, state.sigma );
        }
};
