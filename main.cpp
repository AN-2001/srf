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
    srand( time( NULL ) );
    Polyline3DType curve0;

    constexpr RealType PI = std::numbers::pi;

    const int arcSegments = 40;

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve0.emplace_back( 1.2 * cos( t * PI * 2 ), 1.2 * sin( t * PI * 2 ), 0.0 );
    }

    curve0 = subdivideCurveUsingPlanarDist( curve0, 0.1 );
    Curve2DQueriesClass curveQueries( { curve0 }, 0.005 );

    Polyline2DType projected0 = projectCurve( curve0 );

<<<<<<< Updated upstream
    PointCloudType samples = poissonDiskSampling( curveQueries, 0.05, 40 );
=======
    PointCloudType samples = poissonDiskSampling( curveQueries, 0.1, 40 );
>>>>>>> Stashed changes

    MeshStruct mesh = meshBuild( projected0, samples,
            [ &curve0 ]( int id, int indx ) {
                return curve0[ indx ].z;
            },
            {}, {} );

    SurfaceClass srf( curveQueries );

    for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i ) {
        auto &p = mesh.vertices[ i ];
        p.z = srf( p.xy() );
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
        AABB3DType AABB = computeAABB( mesh );

        for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
            Point3DType p0 = transformed.vertices[ t1 ];
            Point3DType p1 = transformed.vertices[ t2 ];
            Point3DType p2 = transformed.vertices[ t3 ];

            RenderTriangleStruct tri{
                .vertices = { p0, p1, p2 },
<<<<<<< Updated upstream
                .cols = { ( mesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                          ( mesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                          ( mesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
            drawTriangle( tri, img.getView(), 0.0 );
=======
                // .cols = { ( mesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                //           ( mesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                //           ( mesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };

                .cols = { c0, c1, c2 } };
            drawTriangle( tri, img.getView(), 1.0 );
>>>>>>> Stashed changes
        }

        srf.render( img.getView(), trans );

        char buff[1024];
        std::sprintf( buff, "./artifacts/out%03lu.ppm", i );
        std::ofstream file( buff );
        file << img;
    }
    return 0;
}
