#include "integrator.h"
#include "quadratureUnits.h"
#include "surface.h"
#include "triBvh.h"
#include "defs.h"
#include "geom.h"
#include <functional>
#include <vector>

RealType IntegratorClass::integrateEntireDomain() const
{
    std::vector< int > work = bvh.getAll();
    std::function< RealType( int ) >
        workFunction = [&]( int idx ) -> RealType {
                    RealType res = 0.0;
                    if ( types[ idx ] == QuadratureUnitType::TRIANGLE ) {
                        for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                            auto &point = points[ idx, i ];

                            RealType integral = 
                                config.energy( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                            for ( auto &c : config.constraints ) {
                                RealType val = c.constraint( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                                integral += c.lambda * val * val;
                            }

                            res += point.w * integral;
                        }
                    } else {
                        for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                            auto &point = points[ idx, i ];
                            RealType delta = point.S - point.constraint;
                            res += point.w * config.boundaryConditionLambda * delta * delta;
                        }
                    }

                    return res * measures[ idx ];
                };
    return threadPool.postWork( &work, &workFunction );
}

RealType IntegratorClass::integrateDeltaGivenDomain( const CircleType &c1, const CircleType &c2,
                                                const MarkovStateComponent &curr,
                                                const MarkovStateComponent &proposed ) const
{
    std::vector< int > work = bvh.query( c1, c2 );
    std::function< RealType( int ) >
        workFunction = [&]( int idx ) -> RealType {
                    RealType res = 0.0;
                    if ( types[ idx ] == QuadratureUnitType::TRIANGLE ) {
                        for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                            auto &point = points[ idx, i ];
                            const auto &eval0 = curr( Point2DType( point.x, point.y ) );
                            const auto &eval1 = proposed( Point2DType( point.x, point.y ) );

                            RealType proposedS = point.S - eval0.val + eval1.val;
                            RealType proposedSx = point.Sx - eval0.grad.x + eval1.grad.x;
                            RealType proposedSy = point.Sy - eval0.grad.y + eval1.grad.y;

                            RealType proposedSxx = point.Sxx - eval0.hessian[ 0 ] + eval1.hessian[ 0 ];
                            RealType proposedSxy = point.Sxy - eval0.hessian[ 1 ] + eval1.hessian[ 1 ];
                            RealType proposedSyy = point.Syy - eval0.hessian[ 2 ] + eval1.hessian[ 2 ];


                            RealType integral0 = 
                                config.energy( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                            for ( auto &c : config.constraints ) {
                                RealType val = c.constraint( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                                integral0 += c.lambda * val * val;
                            }

                            RealType integral1 = 
                                config.energy( point.x, point.y, proposedS, proposedSx, proposedSy, proposedSxx, proposedSxy, proposedSxy, proposedSyy );
                            for ( auto &c : config.constraints ) {
                                RealType val = c.constraint( point.x, point.y, proposedS, proposedSx, proposedSy, proposedSxx, proposedSxy, proposedSxy, proposedSyy );
                                integral1 += c.lambda * val * val;
                            }

                            res += point.w * ( integral1 - integral0 );
                        }
                    } else {
                        for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                            auto &point = points[ idx, i ];
                            const auto &eval0 = curr( Point2DType( point.x, point.y ) );
                            const auto &eval1 = proposed( Point2DType( point.x, point.y ) );
                            RealType proposedS = point.S - eval0.val + eval1.val;
                            RealType delta0 = point.S - point.constraint;
                            RealType delta1 = proposedS - point.constraint;
                            res += point.w * config.boundaryConditionLambda * ( delta1 * delta1 - delta0 * delta0 );
                        }
                    }

                    return res * measures[ idx ];
                };
    return threadPool.postWork( &work, &workFunction );
}

std::vector< RealType > IntegratorClass::constraintIntegrals() const 
{
    std::vector< RealType > ret;
    std::vector< int > work = bvh.getAll();
    for ( const auto &c : config.constraints ) {
        std::function< RealType( int ) >
            workFunction = [&]( int idx ) -> RealType {
                        RealType res = 0.0;
                        if ( types[ idx ] != QuadratureUnitType::TRIANGLE )
                            return 0.0;

                        for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                            auto &point = points[ idx, i ];
                            RealType integral = 
                                c.constraint( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                            res += point.w * integral * integral;
                        }
                        return res * measures[ idx ];
                    };
        ret.push_back( threadPool.postWork( &work, &workFunction ) );
    }
    return ret;
}

RealType IntegratorClass::boundaryConditionIntegral() const
{
    std::vector< int > work = bvh.getAll();
    std::function< RealType( int ) >
        workFunction = [&]( int idx ) -> RealType {
                    RealType res = 0.0;
                    if ( types[ idx ] != QuadratureUnitType::LINE ) 
                        return 0.0;
                    for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                        auto &point = points[ idx, i ];
                        RealType delta = point.S - point.constraint;
                        res += point.w * delta * delta;
                    }
                    return res * measures[ idx ];
                };
    return threadPool.postWork( &work, &workFunction );
}

RealType IntegratorClass::energyIntegral() const
{
    std::vector< int > work = bvh.getAll();
    std::function< RealType( int ) >
        workFunction = [&]( int idx ) -> RealType {
                    RealType res = 0.0;
                    if ( types[ idx ] == QuadratureUnitType::LINE )
                        return 0.0;

                    for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i ) {
                        auto &point = points[ idx, i ];
                        RealType integral = 
                            config.energy( point.x, point.y, point.S, point.Sx, point.Sy, point.Sxx, point.Sxy, point.Sxy, point.Syy );
                        res += point.w * integral;
                    }
                    return res * measures[ idx ];
                };
    return threadPool.postWork( &work, &workFunction );
}
