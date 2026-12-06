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
    
    

    struct LineQuadPoint
    {
        RealType t;
        RealType weight;
    };

    static constexpr LineQuadPoint LINE_QUAD_POINTS[ QUADRATURE_POINTS_PER_UNIT ] =
    {
        { 0.0254460438286207, 0.0647424830844349 },
        { 0.129234407200303,  0.139852695744638 },
        { 0.297077424311301,  0.190915025252560 },
        { 0.5,                0.208979591836735 },
        { 0.702922575688699,  0.190915025252560 },
        { 0.870765592799697,  0.139852695744638 },
        { 0.974553956171379,  0.0647424830844349 }
    };

}

QuadratureUnitsClass::QuadratureUnitsClass( const MeshStruct &mesh )
{
    AABBs.reserve( mesh.triangles.size() + mesh.boundary.size() );
    centroids.reserve( mesh.triangles.size() + mesh.boundary.size() );
    measures.reserve( mesh.triangles.size() + mesh.boundary.size() );
    points.reserve( ( mesh.triangles.size() + mesh.boundary.size() ) * QUADRATURE_POINTS_PER_UNIT );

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
            points.emplace_back( x, y, q.weight, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 );
        }
        types.emplace_back( QuadratureUnitType::TRIANGLE );
    }

    for ( const auto &[ t1, t2 ] : mesh.boundary ) {
        const Point3DType &p1 = mesh.vertices[ t1 ];
        const Point3DType &p2 = mesh.vertices[ t2 ];
        AABBs.push_back( {{
                { std::min( p1.x, p2.x ), std::min( p1.y, p2.y ) },
                { std::max( p1.x, p2.x ), std::max( p1.y, p2.y ) } }} );
        centroids.emplace_back( ( p1.x + p2.x ) / 2.0, ( p1.y + p2.y ) / 2.0 );
        measures.push_back( vector3Dlen( p2 - p1 ) );
        for ( const auto &q : LINE_QUAD_POINTS )
        {
            const RealType x = ( 1.0 - q.t ) * p1.x + q.t * p2.x;
            const RealType y = ( 1.0 - q.t ) * p1.y + q.t * p2.y;
            const RealType h = ( 1.0 - q.t ) * p1.z + q.t * p2.z;
            points.emplace_back( x, y, q.weight, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, h );
        }
        types.emplace_back( QuadratureUnitType::LINE );
    }

    nestedPoints = NestedPointView( points.data(), points.size() );
}
