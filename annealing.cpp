#include "annealing.h"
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

static inline RealType reflect(
    RealType value,
    RealType lowest );

std::vector< annealingMetricsUnit > annealSurface( RNGClass &rng,
                    SurfaceClass &surface,
                    const IntegratorClass &integrator,
                    std::size_t burnIn,
                    std::size_t cooling,
                    AnnealingScheduleType schedule )
{
    surface.scramble();

    std::vector< annealingMetricsUnit > ret = {};

    std::size_t n = burnIn + cooling;

    ret.reserve( n );
    annealingMetricsUnit unit;

    unit.incrementalIntegral = integrator.integrateEntireDomain();
    unit.fullIntegral = unit.incrementalIntegral;
    unit.accepeted = { { 0, 0, 0 } };
    unit.rejected = { { 0, 0, 0 } };
    unit.energyValue = integrator.energyIntegral();
    unit.constraintValue = integrator.constraintIntegrals();
    unit.boundaryConditionValue = integrator.boundaryConditionIntegral();

    ret.push_back( unit );

    RealType beta = schedule( 0, cooling );

    for ( std::size_t i = 0; i <= n; ++i ) {
        if ( i >= burnIn )
            beta = schedule( i - burnIn, cooling );

        AABB2DType domain;

        MarkovStateComponent &sampled = surface.uniformComponentSample();
        MarkovStateComponent proposal = sampled;

        domain = sampled.domain;

        RealType scaler = std::sqrt( ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y ) );

        int move = rng.uniformIntegerSample( 3 );
        switch ( move )
        {
            case MOVE_MU: {
                Vector2DType rVec = rng.uniformUnitCircleSampler();
                Point2DType newLocation = proposal.mu + rVec;
                proposal.mu = applyBoundaryConditions( domain, newLocation );
                break;
            }
            case MOVE_COEFFICIENT:
                proposal.coefficient += ( rng.uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                break;
            case MOVE_SIGMA:
                proposal.sigma += ( rng.uniformUnitIntervalSampler() - 0.5 ) * 2.0;
                proposal.sigma = reflect( proposal.sigma, scaler * 0.1 );
                break;
        }

        proposal.updateInfluence();

        RealType delta = integrator.integrateDeltaGivenDomain( sampled.influence,
                          proposal.influence,
                          sampled,
                          proposal );

        bool accept = delta <= 0 ||
              rng.uniformUnitIntervalSampler() < std::exp(-beta * delta);

        if ( accept ) {
            surface.commit( sampled, proposal );
            unit.incrementalIntegral = unit.incrementalIntegral + delta;
            unit.accepeted[ move ]++;
        } else {
            unit.rejected[ move ]++;
        }

        if ( i % METRICS_SAMPLING_FREQ == 0 ) {
            unit.fullIntegral = unit.incrementalIntegral;
            unit.energyValue = integrator.energyIntegral();
            unit.constraintValue = integrator.constraintIntegrals();
            unit.boundaryConditionValue = integrator.boundaryConditionIntegral();
            ret.push_back( unit );
            std::fprintf( stderr, "Done with iteration %lu out of %lu\n", i, n );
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
    dist.x = wrap( dist.x, 0, width );
    dist.y = wrap( dist.y, 0, height );
    return domain[ 0 ] + dist;
}

RealType wrap(
    RealType value,
    RealType lower,
    RealType upper )
{
    RealType range = upper - lower;
    RealType x = std::fmod( value - lower, range );

    if ( x < 0.0 )
        x += range;

    return lower + x;
}

static inline RealType reflect(
    RealType value,
    RealType lowest )
{
    if ( value >= lowest )
        return value;
    return 2 * lowest - value;
}
