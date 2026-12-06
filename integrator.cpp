#include "integrator.h"
#include "surface.h"
#include "triBvh.h"
#include "defs.h"
#include "geom.h"
#include <functional>
#include <vector>

RealType IntegratorClass::integrateEntireDomain() const
{
    std::vector< int > work = bvh.getAll();
    std::function< RealType( RealType, RealType, RealType, RealType, RealType ) >
        workFunction = [&]( RealType x, RealType y,
                            RealType S, RealType Sx, RealType Sy ) -> RealType {
                    return energy( x, y, S, Sx, Sy );
                };
    return threadPool.postWork( &work, &workFunction );
}

RealType IntegratorClass::integrateDeltaGivenDomain( const AABB2DType &domain,
                                                const MarkovStateComponent &curr,
                                                const MarkovStateComponent &proposed ) const
{
    std::vector< int > work = bvh.query( domain );
    std::function< RealType( RealType, RealType, RealType, RealType, RealType ) >
        workFunction = [&]( RealType x, RealType y,
                            RealType S, RealType Sx, RealType Sy ) -> RealType {
                    const auto &eval0 = curr( Point2DType( x, y ) );
                    const auto &eval1 = proposed( Point2DType( x, y ) );

                    RealType proposedS = S - eval0.val + eval1.val;
                    RealType proposedSx = Sx - eval0.grad.x + eval1.grad.x;
                    RealType proposedSy = Sy - eval0.grad.y + eval1.grad.y;

                    return energy( x, y, proposedS, proposedSx, proposedSy ) - 
                           energy( x, y, S, Sx, Sy );
                };
    return threadPool.postWork( &work, &workFunction );
}
