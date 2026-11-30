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
    MOVE_MU,
    MOVE_COEFFICIENT,
    MOVE_SIGMA
};

static inline Point2DType applyBoundaryConditions( const AABB2DType &domain,
                                     const Point2DType &point );
inline void scramble( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface );

static inline RealType computeDelta( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface,
                             QuadTreeNodeStruct *node,
                             StateComponentStruct &proposal,
                             const AABB2DType &AABB );
static inline RealType wrap(
    RealType value,
    RealType lower,
    RealType upper );

annealingMetrics annealSurface( const Curve2DQueriesClass &curveQuery,
                    SurfaceClass &surface,
                    std::size_t burnIn,
                    std::size_t cooling,
                    RealType betaStart,
                    RealType betaEnd )
{
    /* Near infinite temperature. */
    scramble( curveQuery, surface );

    annealingMetrics ret = {};

    std::size_t n = burnIn + cooling;

    ret.integrals.reserve( n );

    ret.integrals.push_back( surface.computeIntegral() );

    RealType beta = betaStart;
    bool recomputeInfluence;

    for ( std::size_t i = 0; i < n; ++i ) {
        if ( i >= burnIn ) {
            RealType t = RealType( i - burnIn ) / ( cooling - 1 );
            beta = betaStart + ( betaEnd - betaStart ) * t;
        }
        QuadTreeNodeStruct *node;
        AABB2DType domain;
        std::array< Point2DType, 4 > corners;

        do {
            node = surface.getRandomNode();
            domain = node -> state.domain;
            corners = {
                domain[ 0 ],
                { domain[ 1 ].x, domain[ 0 ].y },
                domain[ 1 ],
                { domain[ 0 ].x, domain[ 1 ].y }
            };
        }  while ( !curveQuery.isInside( corners[ 0 ] ) ||
             !curveQuery.isInside( corners[ 1 ] ) ||
             !curveQuery.isInside( corners[ 2 ] ) ||
             !curveQuery.isInside( corners[ 3 ] ) );

        RealType a = RealType( i ) / n;

        RealType scaler = std::sqrt( ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y ) );
        assert( scaler > 0 && std::isfinite( scaler ) );


        StateComponentStruct proposal = node -> state;

        CircleType prevInfluence( node -> state.mu, node -> state.sigma * INFLUENCE_RADIUS );

        int move = uniformIntegerSample( 3 );
        recomputeInfluence = false;
        switch ( move )
        {
            case MOVE_MU: {
                Vector2DType rVec = uniformUnitCircleSampler();
                Point2DType newLocation = proposal.mu + rVec * scaler;
                proposal.mu = applyBoundaryConditions( domain, newLocation );
                recomputeInfluence = true;
                break;
            }
            case MOVE_COEFFICIENT:
                proposal.coefficient += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler * std::exp( -a * 0.005 );
                proposal.coefficient = wrap( proposal.coefficient, 0, scaler * 5.0 );
                break;
            case MOVE_SIGMA:
                proposal.sigma += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler * std::exp( -a * 0.005 );
                proposal.sigma = wrap( proposal.sigma, scaler, scaler * 4.0 );
                recomputeInfluence = true;
                break;
        }

        CircleType newInfluence( proposal.mu, proposal.sigma * INFLUENCE_RADIUS );
        AABB2DType integrationRegon = AABB2DUnion( computeAABB( prevInfluence ), computeAABB( newInfluence ) );
        RealType delta = computeDelta( curveQuery,
                                       surface,
                                       node,
                                       proposal,
                                       integrationRegon );

        bool accept = delta <= 0 ||
              uniformUnitIntervalSampler() < std::exp(-beta * delta);

        if ( accept ) {
            ret.integrals.push_back( ret.integrals.back() + delta );
            ret.accepeted[ move ]++;
            node -> state = proposal;
            if ( recomputeInfluence )
                surface.recomputeInfluence( node );
        } else {
            ret.rejected[ move ]++;
        }

        if ( i % 1000 == 0 ) {
            std::fprintf( stderr, "Done with iteration %lu out of %lu, accumulated integral %f\n", i, n, ret.integrals.back() );
        }
    }

    return ret;
}

void scramble( const Curve2DQueriesClass &curveQuery,
               SurfaceClass &surface )
{
    for ( auto &n : surface )
    {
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

        Vector2DType rv = uniformUnitSquareSampler();
        Point2DType loc( domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * rv.x,
                         domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * rv.y );

        RealType scaler = std::sqrt( ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y ) );
        n -> state.coefficient = uniformUnitIntervalSampler() * scaler;
        n -> state.sigma = uniformUnitIntervalSampler() * scaler + scaler;
        n -> state.mu = loc;
                        
    }
    surface.recomputeInfluenceNetwork();
}

static inline RealType computeDelta( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface,
                             QuadTreeNodeStruct *node,
                             StateComponentStruct &proposal,
                             const AABB2DType &AABB )
{
    const auto &leaves = surface.leafQuery( AABB );
    RealType res = 0.0;

    for ( const auto &n : leaves ) {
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

        res += surface.integrateDiff( domain, node, proposal );
    }

    return res;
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
