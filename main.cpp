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

static constexpr std::array<uint32_t, 7> lightingPalette = {
    0x10182BFF, // Deep navy
    0x263B59FF, // Slate blue
    0x287C83FF, // Deep teal
    0x70A68AFF, // Muted green
    0xD2A45BFF, // Warm gold
    0xF2D58AFF, // Pale gold
    0xFFF1D0FF  // Warm ivory
};


int main()
{
    srand( time( NULL ) );
    Polyline3DType curve0;
    Polyline3DType curve1;

    constexpr RealType PI = std::numbers::pi;

    const int arcSegments = 40;

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve0.emplace_back( 1.2 * cos( t * PI * 2 ), 1.2 * sin( t * PI * 2 ), 0.0 );
    }

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve1.emplace_back( 0.5 * cos( t * PI * 2 ), 0.5 * sin( t * PI * 2 ), 0.1 );
    }

    curve0 = subdivideCurveUsingPlanarDist( curve0, 0.1 );
    curve1 = subdivideCurveUsingPlanarDist( curve1, 0.1 );
    Curve2DQueriesClass curveQueries( { curve0, curve1 }, 0.005 );

    Polyline2DType projected0 = projectCurve( curve0 );
    Polyline2DType projected1 = projectCurve( curve1 );

    PointCloudType samples = poissonDiskSampling( curveQueries, 0.05, 40 );

    MeshStruct mesh = meshBuild( projected0, samples,
            [ &curve0, &curve1 ]( int id, int indx ) {
                if ( id == 0 )
                    return curve0[ indx ].z;
                return curve1[ indx ].z;
            },
            { projected1 }, { { 0.0, 0.0 } } );

    SurfaceClass srf( curveQueries );

    for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i ) {
        auto &p = mesh.vertices[ i ];
        p.z = srf( p.xy() ).value;
    }

    std::cout << "Built mesh!" << std::endl;
    for ( std::size_t i = 0; i < 200; ++i ) {
        RealType t = ( i / 200.0 );
        
        constexpr RealType isoX = M_PI / 4.0;
        constexpr RealType isoZ = -std::atan( 1.0 / std::sqrt( 2.0 ) );
        
        auto trans = MatTranslate( { 400, 400, 0.0 } ) *
                     MatScale( 200 ) * 
                     MatRotateZ( isoZ  ) * 
                     MatRotateY( M_PI / 4.0 ) *
                     MatRotateX( isoX ) * 
                     MatRotateZ( t * M_PI * 2 );

        MeshStruct transformed = trans * mesh;

        PpmImgClass< 800, 800 > img;
        img.setPalette( lightingPalette );
        // AABB3DType AABB = computeAABB( mesh );

        for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
            Point3DType p0 = transformed.vertices[ t1 ];
            Point3DType p1 = transformed.vertices[ t2 ];
            Point3DType p2 = transformed.vertices[ t3 ];

            Point3DType op0 = mesh.vertices[ t1 ];
            Point3DType op1 = mesh.vertices[ t2 ];
            Point3DType op2 = mesh.vertices[ t3 ];

            Vector2DType g0 = srf( op0.xy() ).gradient;
            Vector2DType g1 = srf( op1.xy() ).gradient;
            Vector2DType g2 = srf( op2.xy() ).gradient;

            Vector3DType n0 =  vector3Dnormalize( { -g0.x, -g0.y, 1 } );
            Vector3DType n1 =  vector3Dnormalize( { -g1.x, -g1.y, 1 } );
            Vector3DType n2 =  vector3Dnormalize( { -g2.x, -g2.y, 1 } );

            Point3DType lightPos{ cos( t * PI * 4.0 ), sin( t * PI * 4.0 ), 1.0 };
            Vector3DType toLight0 = vector3Dnormalize( lightPos - op0 ); 
            Vector3DType toLight1 = vector3Dnormalize( lightPos - op1 ); 
            Vector3DType toLight2 = vector3Dnormalize( lightPos - op2 ); 

            RealType c0 = std::max( 0.0, vector3DdotProduct( n0, toLight0 ) );
            RealType c1 = std::max( 0.0, vector3DdotProduct( n1, toLight1 ) );
            RealType c2 = std::max( 0.0, vector3DdotProduct( n2, toLight2 ) );


            RenderTriangleStruct tri{
                .vertices = { p0, p1, p2 },
                // .cols = { ( mesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                //           ( mesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                //           ( mesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };

                .cols = { c0, c1, c2 } };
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
