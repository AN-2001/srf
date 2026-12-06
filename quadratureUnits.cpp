#include "quadratureUnits.h"
#include "geom.h"

namespace {
    struct QuadPoint
    {
        RealType a, b, c;
        RealType weight;
    };

    static constexpr QuadPoint QUAD_POINTS[ QUADRATURE_POINTS_PER_UNIT ] =
    {
        { 1.0 / 3.0,       1.0 / 3.0,       1.0 / 3.0,       0.225000000000000 },

        { 0.059715871789770, 0.470142064105115, 0.470142064105115, 0.132394152788506 },
        { 0.470142064105115, 0.059715871789770, 0.470142064105115, 0.132394152788506 },
        { 0.470142064105115, 0.470142064105115, 0.059715871789770, 0.132394152788506 },

        { 0.797426985353087, 0.101286507323456, 0.101286507323456, 0.125939180544827 },
        { 0.101286507323456, 0.797426985353087, 0.101286507323456, 0.125939180544827 },
        { 0.101286507323456, 0.101286507323456, 0.797426985353087, 0.125939180544827 }
    };
}

QuadratureUnitsClass::QuadratureUnitsClass( const MeshStruct &mesh )
{
    AABBs.reserve( mesh.triangles.size() );
    centroids.reserve( mesh.triangles.size() );
    measures.reserve( mesh.triangles.size() );
    points.reserve( mesh.triangles.size() * QUADRATURE_POINTS_PER_UNIT );

    for ( const auto &[ t1, t2, t3 ] : mesh.triangles ) {
        Triangle2DType tri{ mesh.vertices[ t1 ].xy(), mesh.vertices[ t2 ].xy(), mesh.vertices[ t3 ].xy() };

        AABBs.push_back( computeAABB( tri ) );
        centroids.emplace_back( ( tri.p1.x + tri.p2.x + tri.p3.x ) / 3.0,
                                ( tri.p1.y + tri.p2.y + tri.p3.y ) / 3.0 );
        measures.emplace_back(  Triangle2DArea( tri ) );
        for ( const auto &q : QUAD_POINTS ) 
        {
            const RealType x =
                q.a * tri.p1.x +
                q.b * tri.p2.x +
                q.c * tri.p3.x;
            const RealType y =
                q.a * tri.p1.y +
                q.b * tri.p2.y +
                q.c * tri.p3.y;
            points.emplace_back( x, y, q.weight, 0.0, 0.0 );
        }
    }
    nestedPoints = NestedPointView( points.data(), points.size() );
}
