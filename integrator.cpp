#include "integrator.h"
#include "bvh.h"
#include "defs.h"
#include "geom.h"
#include "surface.h"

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
    RealType res = 0.0;
    for ( const auto &tri : bvh.getAll() ) {
        res += integrateTriangle( tri, [&]( RealType x, RealType y ) -> RealType {
                    auto grad = surface( Point2DType( x, y ) ).gradient;
                    return std::sqrt( 1 + vector2DdotProduct( grad, grad ) );
                });
    }
    return res;
}

RealType IntegratorClass::integrateDeltaGivenDomain( const AABB2DType &domain,
                                                     const QuadTreeNodeStruct *node,
                                                     const StateComponentStruct &proposal ) const
{
    RealType res = 0.0;
    for ( const auto &tri : bvh.query( domain ) ) {
        res += integrateTriangle(
            tri,
            [&](RealType x, RealType y) -> RealType
            {
                Point2DType p(x, y);

                const auto baseline = surface(p, node).gradient;

                const auto oldGrad =
                    baseline +
                    surface.evalSingleState(node->state, p).gradient;

                const auto newGrad =
                    baseline +
                    surface.evalSingleState(proposal, p).gradient;

                const RealType oldValue =
                    std::sqrt(1.0 + vector2DdotProduct(oldGrad, oldGrad));

                const RealType newValue =
                    std::sqrt(1.0 + vector2DdotProduct(newGrad, newGrad));

                return newValue - oldValue;
            } );
    }
    return res;
}
