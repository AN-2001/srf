#include "integrator.h"
#include "defs.h"
#include "geom.h"
#include "surface.h"

namespace
{
    struct QuadPoint
    {
        RealType a, b, c;
        RealType weight;
    };

    constexpr QuadPoint QUAD_POINTS[7] =
    {
        { 1.0 / 3.0,       1.0 / 3.0,       1.0 / 3.0,       0.225000000000000 },

        { 0.059715871789770, 0.470142064105115, 0.470142064105115, 0.132394152788506 },
        { 0.470142064105115, 0.059715871789770, 0.470142064105115, 0.132394152788506 },
        { 0.470142064105115, 0.470142064105115, 0.059715871789770, 0.132394152788506 },

        { 0.797426985353087, 0.101286507323456, 0.101286507323456, 0.125939180544827 },
        { 0.101286507323456, 0.797426985353087, 0.101286507323456, 0.125939180544827 },
        { 0.101286507323456, 0.101286507323456, 0.797426985353087, 0.125939180544827 }
    };

    template < typename Function >
    inline RealType integrateTriangle(
        const Triangle2DType &tri,
        Function &&function )
    {
        RealType result = 0.0;

        const RealType area = Triangle2DArea( tri );

        for ( const auto &qp : QUAD_POINTS )
        {
            const RealType x =
                qp.a * tri.p1.x +
                qp.b * tri.p2.x +
                qp.c * tri.p3.x;

            const RealType y =
                qp.a * tri.p1.y +
                qp.b * tri.p2.y +
                qp.c * tri.p3.y;

            result += qp.weight * function( x, y );
        }

        return area * result;
    }
}


RealType IntegratorClass::integrateEntireDomain() const
{
    RealType res = 0.0;
    for ( const auto &[ t1, t2, t3 ] : mesh.triangles ) {
        Triangle2DType tri( mesh.vertices[ t1 ].xy(), mesh.vertices[ t2 ].xy(), mesh.vertices[ t3 ].xy() );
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
    for ( const auto &[ t1, t2, t3 ] : mesh.triangles ) {
        Triangle2DType tri( mesh.vertices[ t1 ].xy(), mesh.vertices[ t2 ].xy(), mesh.vertices[ t3 ].xy() );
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
