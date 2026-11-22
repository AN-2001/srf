#include <cmath>
#include <cstdio>
#include <fstream>
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "ppm.h"
#include "render.h"
#include "sampler.h"
#include "surface.h"
#include "annealing.h"

int main()
{
    Polyline3DType curve0, curve1, curve2;

    constexpr RealType PI = std::numbers::pi;

    curve0.emplace_back(  1.0,  1.0, 0.0 );
    curve0.emplace_back( -1.0,  1.0, 0.0 );
    curve0.emplace_back( -1.0, -1.0, 0.0 );
    curve0.emplace_back(  1.0, -1.0, 0.0 );


    const int arcSegments = 40;
    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve1.emplace_back( 0.25 * cos( t * PI * 2 ) + 0.5, 0.25 * sin( t * PI * 2 ), 1.0 );
    }

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve2.emplace_back( 0.25 * cos( t * PI * 2 ) - 0.5, 0.25 * sin( t * PI * 2 ), 1.0 );
    }


    curve0 = subdivideCurveUsingPlanarDist( curve0, 0.1 );
    curve1 = subdivideCurveUsingPlanarDist( curve1, 0.1 );
    curve2 = subdivideCurveUsingPlanarDist( curve2, 0.1 );

    Polyline2DType projected0 = projectCurve( curve0 );
    Polyline2DType projected1 = projectCurve( curve1 );
    Polyline2DType projected2 = projectCurve( curve2 );
    std::vector< Polyline2DType > curves = { projected0, projected1, projected2 };
    AABB2DType curvesAABB = computeAABB( curves );
    PointCloudType samples = poissonDiskSampling( curves, 0.05, 50 );

    auto distGrid = computeDistanceGrid( curves, curvesAABB, 0.01 );
    const RealType gridSize = 0.01 / std::sqrt( 2 );
    const std::size_t gridWidth = static_cast< std::size_t >( std::ceil( ( curvesAABB[ 1 ].x - curvesAABB[ 0 ].x ) / gridSize ) );
    const std::size_t gridHeight = static_cast< std::size_t >( std::ceil( ( curvesAABB[ 1 ].y - curvesAABB[ 0 ].y ) / gridSize ) );
    std::mdspan< RealType, std::dextents< std::size_t, 2 > > distGridView( distGrid.data(), gridHeight + 1, gridWidth + 1 );

    SurfaceStruct surface = buildSurface( projected0, samples,
            [ &curve0, &curve1, &curve2 ]( int id, int indx ) {
                if ( id == 0 )
                    return curve0[ indx ].z;
                if ( id == 1 )
                    return curve1[ indx ].z;
                return curve2[ indx ].z;
            },
            { projected1, projected2 }, { { 0.5, 0.0 }, { -0.5, 0.0 } } );

    // annealSurface( surface );

    for ( auto &p : surface.vertices ) {
        RealType dist = approxDistToBoundary( distGridView, gridSize, Point2DType{ p.x, p.y } - curvesAABB[ 0 ] );
        RealType fallOff = 1.0 - exp( -dist / 0.1 );
        RealType d = vector2Dlen( { p.x, p.y } );
        RealType f = exp( -d*d );

        p.z = f * fallOff + 1.0 * ( 1 - fallOff );
    }

    SurfaceStruct transformed = MatTranslate( { 400, 400, 0.0 } ) *
                                MatScale( 200 ) *
                                surface;
    // AABB3DType AABB = computeAABB( transformed );

    PpmImgClass< 800, 800 > img;
    for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
        Point3DType p0 = transformed.vertices[ t1 ];
        Point3DType p1 = transformed.vertices[ t2 ];
        Point3DType p2 = transformed.vertices[ t3 ];

        Point3DType op0 = surface.vertices[ t1 ];
        Point3DType op1 = surface.vertices[ t2 ];
        Point3DType op2 = surface.vertices[ t3 ];

        RenderTriangleStruct tri{
            .vertices = { p0, p1, p2 },
            // .cols = { ( p0.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
            //           ( p1.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
            //           ( p2.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
            .cols = { op0.z, op1.z, op2.z } };
                      
        drawTriangle( tri, img.getView() );
    }

    char buff[1024];
    std::sprintf( buff, "out.ppm" );
    std::ofstream file( buff );
    file << img;

    for ( std::size_t i = 0; i <= 200; ++i ) {
        RealType t = ( i / 200.0 );
        RealType a = ( std::clamp( t, 0.2, 0.5 ) - 0.2 ) / ( 0.5 - 0.2 );
        
        RealType b = ( std::max( t, 0.5 )  - 0.5 ) / 0.5;
        constexpr RealType isoX = M_PI / 4.0;
        constexpr RealType isoZ = -std::atan( 1.0 / std::sqrt( 2.0 ) );
        
        a = a * a;

        SurfaceStruct transformed = MatTranslate( { 400, 400, 0.0 } ) *
                                    MatScale( 200 ) *
                                    MatRotateZ( a * isoZ  ) * 
                                    MatRotateY( a * M_PI / 4.0 ) *
                                    MatRotateX( a * isoX ) * 
                                    MatRotateZ( b * M_PI * 2 ) *
                                    surface;
        // AABB3DType AABB = computeAABB( transformed );

        PpmImgClass< 800, 800 > img;
        for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
            Point3DType p0 = transformed.vertices[ t1 ];
            Point3DType p1 = transformed.vertices[ t2 ];
            Point3DType p2 = transformed.vertices[ t3 ];

            Point3DType op0 = surface.vertices[ t1 ];
            Point3DType op1 = surface.vertices[ t2 ];
            Point3DType op2 = surface.vertices[ t3 ];

            RenderTriangleStruct tri{
                .vertices = { p0, p1, p2 },
                // .cols = { ( p0.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
                //           ( p1.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
                //           ( p2.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
                .cols = { op0.z, op1.z, op2.z } };
                          
            drawTriangle( tri, img.getView() );
        }

        char buff[1024];
        std::sprintf( buff, "./artifacts/out%03lu.ppm", i );
        std::ofstream file( buff );
        file << img;
    }
    return 0;
}
