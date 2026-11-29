#include "annealing.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "random.h"
#include "surface.h"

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
                             const SurfaceClass &surface,
                             const AABB2DType &AABB );

void annealSurface( const Curve2DQueriesClass &curveQuery,
                    SurfaceClass &surface,
                    std::size_t burnIn,
                    std::size_t cooling,
                    RealType betaStart,
                    RealType betaEnd )
{
    std::size_t n = burnIn + cooling;
    RealType beta = betaStart;
    bool recomputeInfluence;

    /* Near infinite temperature. */
    scramble( curveQuery, surface );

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

        /* TODO: remove the magic number here! */
        CircleType prevInfluence = CircleType( node -> state.mu, node -> state.sigma * 3.0 );

        int move = uniformIntegerSample( 3 );
        recomputeInfluence = false;
        switch ( move )
        {
            case MOVE_MU: {
                Vector2DType rVec = uniformUnitCircleSampler();
                Point2DType newLocation = proposal.mu + rVec * scaler * 0.1;
                proposal.mu = applyBoundaryConditions( domain, newLocation );
                recomputeInfluence = true;
                break;
            }
            case MOVE_SIGMA:
                proposal.sigma += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler * 0.1;
                proposal.sigma = std::abs( proposal.sigma );
                recomputeInfluence = true;
                break;
            case MOVE_COEFFICIENT:
                proposal.coefficient += ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 * scaler * 0.1;
                break;
        }

        CircleType newInfluence = CircleType( proposal.mu, proposal.sigma * 3.0 );

        CircleType integrationCircle = circleUnion( prevInfluence, newInfluence );
        RealType prevIntegral = computeIntegral( curveQuery,
                                surface,
                                computeAABB( integrationCircle ) );
        std::swap( node -> state, proposal );

        RealType newIntegral = computeIntegral( curveQuery,
                                surface,
                                computeAABB( integrationCircle ) );
        RealType delta = newIntegral - prevIntegral;
        RealType acceptanceProbability = std::exp( -beta * delta );

        /* A swap is a rejection! */
        if ( RealType sample = uniformUnitIntervalSampler(); sample > acceptanceProbability )
            std::swap( node -> state, proposal );
        else if ( recomputeInfluence ) /* If not rejected check if we need to recompute the influence! */
            surface.recomputeInfluence( node );
    }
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

        Vector2DType rvec = uniformUnitSquareSampler();
        n -> state.coefficient = ( uniformUnitIntervalSampler() - 0.5 ) * 2.0 ;
        n -> state.sigma = uniformUnitIntervalSampler() * std::sqrt( area );
        n -> state.mu = { domain[ 0 ].x + ( domain[ 1 ].x - domain[ 0 ].x ) * rvec.x,
                          domain[ 0 ].y + ( domain[ 1 ].y - domain[ 0 ].y ) * rvec.y };
    }
    surface.recomputeInfluenceNetwork();
}

RealType computeIntegral( const Curve2DQueriesClass &curveQuery,
                          const SurfaceClass &surface,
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
                RealType u0 = RealType( i ) / INTEGRATION_COLS;
                RealType v0 = RealType( j ) / INTEGRATION_COLS;

                RealType u1 = RealType( i + 1 ) / INTEGRATION_COLS;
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
                const auto &eval = surface( mid );
                res += area * std::sqrt( 1 + vector2DdotProduct( eval.gradient, eval.gradient ) );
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
