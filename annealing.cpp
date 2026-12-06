#include "annealing.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "random.h"
#include "surface.h"
#include <cassert>
#include <cmath>
#include <cstdio>

enum MovesEnum {
    MOVE_MU = 0,
    MOVE_COEFFICIENT = 1,
    MOVE_SIGMA = 2
};

static inline Point2DType applyBoundaryConditions( const AABB2DType &domain,
                                     const Point2DType &point );

static inline RealType wrap(
    RealType value,
    RealType lower,
    RealType upper );

annealingMetrics annealSurface( const Curve2DQueriesClass &curveQuery,
                    SurfaceClass &surface,
                    const IntegratorClass &integrator,
                    std::size_t burnIn,
                    std::size_t cooling,
                    RealType betaStart,
                    RealType betaEnd )
{
    surface.scramble();

    annealingMetrics ret = {};

    std::size_t n = burnIn + cooling;

    ret.integrals.reserve( n );

    ret.integrals.push_back( integrator.integrateEntireDomain() );

    RealType beta = betaStart;

    for ( std::size_t i = 0; i < n; ++i ) {
        if ( i >= burnIn ) {
            RealType t = RealType( i - burnIn ) / ( cooling - 1 );
            beta = betaStart + ( betaEnd - betaStart ) * t;
        }
        AABB2DType domain;

        MarkovStateComponent &sampled = surface.uniformComponentSample();
        MarkovStateComponent proposal = sampled;

        domain = sampled.domain;

        RealType scaler = std::sqrt( ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y ) );

        int move = uniformIntegerSample( 2 );
        switch ( move )
        {
            case MOVE_MU: {
                Vector2DType rVec = uniformUnitCircleSampler();
                Point2DType newLocation = proposal.mu + rVec;
                proposal.mu = applyBoundaryConditions( domain, newLocation );
                proposal.updateInfluence();
                break;
            }
            case MOVE_COEFFICIENT:
                proposal.coefficient += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                break;
            case MOVE_SIGMA:
                proposal.sigma += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                proposal.sigma = wrap( proposal.sigma, scaler * 0.1, scaler * 10.0 );
                proposal.updateInfluence();
                break;
        }

        auto prevInfluence = computeAABB( sampled.influence );
        auto proposedInfluence = computeAABB( proposal.influence );
        auto region = AABB2DUnion( prevInfluence, proposedInfluence );
        RealType prevIntegral = integrator.integrateGivenDomain( region );

        surface.propose( sampled, proposal );

        RealType newIntegral = integrator.integrateGivenDomain( region );

        RealType delta = newIntegral - prevIntegral;

        bool accept = delta <= 0 ||
              uniformUnitIntervalSampler() < std::exp(-beta * delta);

        if ( accept ) {
            surface.commit();
            ret.integrals.push_back( ret.integrals.back() + delta );
            ret.accepeted[ move ]++;
        } else {
            surface.discard();
            ret.rejected[ move ]++;
        }

        if ( i % 1000 == 0 ) {
            std::fprintf( stderr, "Done with iteration %lu out of %lu, accumulated integral %f, real integral %f\n", i, n, ret.integrals.back(), integrator.integrateEntireDomain() );
        }
    }

    return ret;
}

Point2DType applyBoundaryConditions( const AABB2DType &domain,
                                     const Point2DType &point )
{
    Vector2DType dist = point - domain[ 0 ];
    RealType width = domain[ 1 ].x - domain[ 0 ].x;
    RealType height = domain[ 1 ].y - domain[ 0 ].y;
    dist.x = std::fmod( std::fmod( dist.x, width ) + width, width );
    dist.y = std::fmod( std::fmod( dist.y, height ) + height, height );
    return domain[ 0 ] + dist;
}

RealType wrap(
    RealType value,
    RealType lower,
    RealType upper )
{
    RealType range = upper - lower;
    assert( range > EPS );

    RealType x = std::fmod( value - lower, range );

    if ( x < 0.0 )
        x += range;

    return lower + x;
}
