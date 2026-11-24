#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "ppm.h"
#include "render.h"
#include "sampler.h"
#include "mesh.h"
#include "surface.h"

int main()
{
<<<<<<< Updated upstream
    Polyline3DType curve0, curve1, curve2;
=======
    srand( time( NULL ) );
    Polyline3DType curve0;
>>>>>>> Stashed changes

    constexpr RealType PI = std::numbers::pi;

    // curve0.emplace_back(  1.0,  1.0, 0.0 );
    // curve0.emplace_back( -1.0,  1.0, 0.0 );
    // curve0.emplace_back( -1.0, -1.0, 0.0 );
    // curve0.emplace_back(  1.0, -1.0, 0.0 );


    const int arcSegments = 40;

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve0.emplace_back( 1.2 * cos( t * PI * 2 ), 1.2 * sin( t * PI * 2 ), 0.0 );
    }

<<<<<<< Updated upstream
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
    Curve2DQueriesClass curveQueries( { curve0, curve1, curve2 }, 0.005 );

    Polyline2DType projected0 = projectCurve( curve0 );
    Polyline2DType projected1 = projectCurve( curve1 );
    Polyline2DType projected2 = projectCurve( curve2 );
    std::vector< Polyline2DType > curves = { projected0, projected1, projected2 };
    PointCloudType samples = uniformSampling( curveQueries, 20 );

    MeshStruct mesh = meshBuild( projected0, samples,
            [ &curve0, &curve1, &curve2 ]( int id, int indx ) {
                if ( id == 0 )
                    return curve0[ indx ].z;
                if ( id == 1 )
                    return curve1[ indx ].z;
                return curve2[ indx ].z;
            },
            { projected1, projected2 }, { { 0.5, 0.0 }, { -0.5, 0.0 } } );

    for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i ) {
        auto &p = mesh.vertices[ i ];
        RealType dist = curveQueries.approxDistToBoundary( p.xy() );
        RealType fallOff = 1.0 - computeGaussian( dist, 0.0, 0.05 );
        RealType f = computeGaussian( p.xy(), { -1.0, 0.0 }, 1.0 );
        RealType baseline = curveQueries.approxHeightOnClosestBoundary( Point2DType{ p.x, p.y } );
        p.z = f * fallOff + baseline * ( 1 - fallOff );
=======
    curve0 = subdivideCurveUsingPlanarDist( curve0, 0.1 );
    Curve2DQueriesClass curveQueries( { curve0  }, 0.005 );

    Polyline2DType projected0 = projectCurve( curve0 );
    std::vector< Polyline2DType > curves = { projected0 };
    PointCloudType samples = uniformSampling( curveQueries, 40 );

    MeshStruct mesh = meshBuild( projected0, samples,
            [ &curve0 ]( int id, int indx ) {
                return curve0[ indx ].z;
            },
            {}, {} );

    SurfaceClass srf( curveQueries );

    for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i ) {
        auto &p = mesh.vertices[ i ];
        p.z = srf( p.xy() );
>>>>>>> Stashed changes
    }

    std::cout << "Built mesh!" << std::endl;

    MeshStruct transformed = MatTranslate( { 400, 400, 0.0 } ) *
                                MatScale( 200 ) *
                                mesh;
    // AABB3DType AABB = computeAABB( transformed );

    PpmImgClass< 800, 800 > img;
    for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
        Point3DType p0 = transformed.vertices[ t1 ];
        Point3DType p1 = transformed.vertices[ t2 ];
        Point3DType p2 = transformed.vertices[ t3 ];

        Point3DType op0 = mesh.vertices[ t1 ];
        Point3DType op1 = mesh.vertices[ t2 ];
        Point3DType op2 = mesh.vertices[ t3 ];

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

<<<<<<< Updated upstream
        MeshStruct transformed = MatTranslate( { 400, 400, 0.0 } ) *
                                    MatScale( 200 ) *
                                    MatRotateZ( a * isoZ  ) * 
                                    MatRotateY( a * M_PI / 4.0 ) *
                                    MatRotateX( a * isoX ) * 
                                    MatRotateZ( b * M_PI * 2 ) *
                                    mesh;
        // AABB3DType AABB = computeAABB( transformed );
=======
        PpmImgClass< 800, 800 > img;

        auto trans = MatTranslate( { 400, 400, 0.0 } ) *
            MatScale( 200 ) *
            MatRotateZ( a * isoZ  ) * 
            MatRotateY( a * M_PI / 4.0 ) *
            MatRotateX( a * isoX ) * 
            MatRotateZ( b * M_PI * 2 );
        MeshStruct transformed = trans * mesh;

        AABB3DType AABB = computeAABB( mesh );
>>>>>>> Stashed changes

        PpmImgClass< 800, 800 > img;
        for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
            Point3DType p0 = transformed.vertices[ t1 ];
            Point3DType p1 = transformed.vertices[ t2 ];
            Point3DType p2 = transformed.vertices[ t3 ];

            Point3DType op0 = mesh.vertices[ t1 ];
            Point3DType op1 = mesh.vertices[ t2 ];
            Point3DType op2 = mesh.vertices[ t3 ];

            RenderTriangleStruct tri{
                .vertices = { p0, p1, p2 },
<<<<<<< Updated upstream
                // .cols = { ( p0.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
                //           ( p1.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
                //           ( p2.z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
                .cols = { op0.z, op1.z, op2.z } };
=======
                .cols = { ( mesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                          ( mesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                          ( mesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
>>>>>>> Stashed changes
                          
            drawTriangle( tri, img.getView() );
        }

        srf.render( img.getView(), trans );

        char buff[1024];
        std::sprintf( buff, "./artifacts/out%03lu.ppm", i );
        std::ofstream file( buff );
        file << img;
    }
    return 0;
}
