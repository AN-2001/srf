#include "annealing.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "random.h"
#include "surface.h"
#include <cstdio>

enum MovesEnum {
    MOVE_MU,
    MOVE_SIGMA,
    MOVE_COEFFICIENT
};

static constexpr std::size_t INTEGRATION_ROWS = 6;
static constexpr std::size_t INTEGRATION_COLS = 6;

static inline Point2DType applyBoundaryConditions( const AABB2DType &domain,
                                     const Point2DType &point );
static inline void scramble( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface );

static inline RealType computeIntegral( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface,
                             const AABB2DType &AABB );

static inline RealType computeDelta( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface,
                             QuadTreeNodeStruct *node,
                             StateComponentStruct &proposal,
                             const AABB2DType &AABB );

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

    ret.integrals.push_back( computeIntegral( curveQuery, surface, curveQuery.AABB ) );

    RealType beta = betaStart;
    bool recomputeInfluence;

    for ( std::size_t i = 0; i < n; ++i ) {
        if ( i >= burnIn ) {
            RealType t = RealType( i - burnIn ) / ( cooling - 1 );
            beta = betaStart + ( betaEnd - betaStart ) * t;
        }

        QuadTreeNodeStruct *node = surface.getRandomNode();
        AABB2DType &domain = node -> state.domain;

        RealType area = ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y );
        RealType scaler = std::sqrt( area );

        StateComponentStruct proposal = node -> state;

        CircleType prevInfluence = CircleType( node -> state.mu, node -> state.sigma * INFLUENCE_RADIUS );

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
            case MOVE_SIGMA:
                proposal.sigma += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler;
                proposal.sigma = std::abs( proposal.sigma );
                recomputeInfluence = true;
                break;
            case MOVE_COEFFICIENT:
                proposal.coefficient += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler;
                break;
        }

        CircleType newInfluence = CircleType( proposal.mu, proposal.sigma * INFLUENCE_RADIUS );
        CircleType integrationCircle = circleUnion( prevInfluence, newInfluence );
        RealType delta = computeDelta( curveQuery,
                                       surface,
                                       node,
                                       proposal,
                                       computeAABB( integrationCircle ) );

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
            // std::fprintf( stderr, "Done with iteration %lu out of %lu, accumulated integral %f, real integral %f \n", i, n, ret.integrals.back(), computeIntegral( curveQuery, surface, curveQuery.AABB ) );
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

        RealType area = ( domain[ 1 ].x - domain[ 0 ].x ) * ( domain[ 1 ].y - domain[ 0 ].y );
        RealType scaler = std::sqrt( area );

        Vector2DType rvec = uniformUnitSquareSampler();
        n -> state.coefficient = ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler ;
        n -> state.sigma = uniformUnitIntervalSampler() * scaler;
        n -> state.mu = { domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * rvec.x,
                          domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * rvec.y };
    }
    surface.recomputeInfluenceNetwork();
}

static inline RealType computeIntegral( const Curve2DQueriesClass &curveQuery,
                             SurfaceClass &surface,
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
        for ( std::size_t i = 0; i < INTEGRATION_ROWS; ++i ) {
            for ( std::size_t j = 0; j < INTEGRATION_COLS; ++j ) {
                RealType u0 = RealType( i ) / INTEGRATION_ROWS;
                RealType v0 = RealType( j ) / INTEGRATION_COLS;

                RealType u1 = RealType( i + 1 ) / INTEGRATION_ROWS;
                RealType v1 = RealType( j + 1 ) / INTEGRATION_COLS;

                Point2DType p0 = {
                    domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u0,
                    domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v0
                }, p1 = {
                    domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u1,
                    domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v1
                };
                Point2DType mid = p0 + ( p1 - p0 ) * 0.5;
                RealType area = ( p1.x - p0.x ) * ( p1.y - p0.y );

                auto eval = surface( mid );

                RealType val = std::sqrt( 1 + vector2DdotProduct( eval.gradient, eval.gradient ) );

                res += area * val;
            }
        }
    }
    return res;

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
        for ( std::size_t i = 0; i < INTEGRATION_ROWS; ++i ) {
            for ( std::size_t j = 0; j < INTEGRATION_COLS; ++j ) {
                RealType u0 = RealType( i ) / INTEGRATION_ROWS;
                RealType v0 = RealType( j ) / INTEGRATION_COLS;

                RealType u1 = RealType( i + 1 ) / INTEGRATION_ROWS;
                RealType v1 = RealType( j + 1 ) / INTEGRATION_COLS;

                Point2DType p0 = {
                    domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u0,
                    domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v0
                }, p1 = {
                    domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * u1,
                    domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * v1
                };
                Point2DType mid = p0 + ( p1 - p0 ) * 0.5;
                RealType area = ( p1.x - p0.x ) * ( p1.y - p0.y );

                auto baseline = surface( mid, node );
                auto eval0 = surface.evalSingleState( node -> state, mid );
                auto eval1 = surface.evalSingleState( proposal, mid );

                Vector2DType grad0 = baseline.gradient + eval0.gradient;
                Vector2DType grad1 = baseline.gradient + eval1.gradient;

                RealType val0 = std::sqrt( 1 + vector2DdotProduct( grad0, grad0 ) );
                RealType val1 = std::sqrt( 1 + vector2DdotProduct( grad1, grad1 ) );

                res += area * ( val1 - val0 );
            }
        }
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
