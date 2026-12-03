#include "integrator.h"
#include "bvh.h"
#include "defs.h"
#include "geom.h"
#include "surface.h"
#include <functional>
#include <vector>

namespace
{
    template < typename Function >
    inline RealType integrateTriangle(
        const IntegrationTriangleStruct &tri,
        Function &&function )
    {
        RealType result = 0.0;
        for ( const auto &qp : tri.quadraturePoints )
            result += qp.z * function( qp.x, qp.y );
        return tri.area * result;
    }
}

RealType IntegratorClass::integrateEntireDomain() const
{
    std::vector< IntegrationTriangleStruct > work = bvh.getAll();
    std::function< RealType( RealType, RealType )> workFunction = [&]( RealType x, RealType y ) -> RealType {
                    auto eval = surface( Point2DType( x, y ) );
                    return energy( x, y, eval.value, eval.gradient.x, eval.gradient.y );
                };
    return threadPool.postWork( &work, &workFunction );
}

RealType IntegratorClass::integrateDeltaGivenDomain( const AABB2DType &domain,
                                                     const QuadTreeNodeStruct *node,
                                                     const StateComponentStruct &proposal ) const
{
    std::vector< IntegrationTriangleStruct > work = bvh.query( domain );
    std::function< RealType( RealType, RealType ) > workFunction = 
        [&](RealType x, RealType y) -> RealType
        {
            Point2DType p( x, y );

            const auto baseline = surface( p, node );
            const auto oldState = surface.evalSingleState( node -> state, p );
            const auto newState = surface.evalSingleState( proposal, p );

            RealType oldVal = baseline.value + oldState.value;
            RealType newVal = baseline.value + newState.value;

            Vector2DType oldGradient = baseline.gradient + oldState.gradient;
            Vector2DType newGradient = baseline.gradient + newState.gradient;

            return energy( x, y, newVal, newGradient.x, newGradient.y ) - 
                energy( x, y, oldVal, oldGradient.x, oldGradient.y );
        };
    return threadPool.postWork( &work, &workFunction );
}
