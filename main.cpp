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

int main()
{
    Polyline3DType curve0, curve1;

    constexpr RealType PI = std::numbers::pi;

    const int arcSegments = 40;

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve0.emplace_back( cos( t * PI * 2 ), sin( t * PI * 2 ), 0.0 );
    }

    for ( std::size_t i = 0; i <= arcSegments; ++i ) { 
        RealType t = ( i / 40.0 );
        curve1.emplace_back( 0.5 * cos( t * PI * 2 ), 0.5 * sin( t * PI * 2 ), 1.0 );
    }


    curve0 = subdivideCurveUsingPlanarDist( curve0, 0.1 );
    curve1 = subdivideCurveUsingPlanarDist( curve1, 0.1 );
    Curve2DQueriesClass curveQueries( { curve0, curve1  }, 0.005 );

    Polyline2DType projected0 = projectCurve( curve0 );
    Polyline2DType projected1 = projectCurve( curve1 );
    std::vector< Polyline2DType > curves = { projected0, projected1 };
    PointCloudType samples = uniformSampling( curveQueries, 20 );

    MeshStruct mesh = meshBuild( projected0, samples,
            [ &curve0, &curve1 ]( int id, int indx ) {
                if ( id == 0 )
                    return curve0[ indx ].z;
                return curve1[ indx ].z;
            },
            { projected1 }, { { 0.0, 0.0 } } );

    for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i ) {
        auto &p = mesh.vertices[ i ];
        RealType dist = curveQueries.approxDistToBoundary( p.xy() );
        RealType fallOff = 1.0 - computeGaussian( dist, 0.0, 0.05 );
        RealType f = computeGaussian( p.xy(), { 0.0, 0.0 }, 1.0 );
        RealType baseline = curveQueries.approxHeightOnClosestBoundary( Point2DType{ p.x, p.y } );
        p.z = f * fallOff + baseline * ( 1 - fallOff );
    }

    std::cout << "Built mesh!" << std::endl;

    for ( std::size_t i = 0; i <= 200; ++i ) {
        RealType t = ( i / 200.0 );
        RealType a = ( std::clamp( t, 0.2, 0.5 ) - 0.2 ) / ( 0.5 - 0.2 );
        
        RealType b = ( std::max( t, 0.5 )  - 0.5 ) / 0.5;
        constexpr RealType isoX = M_PI / 4.0;
        constexpr RealType isoZ = -std::atan( 1.0 / std::sqrt( 2.0 ) );
        
        a = a * a;

        PpmImgClass< 400, 400 > img;

        MeshStruct transformed = MatTranslate( { 200, 200, 0.0 } ) *
                                    MatScale( 100 ) *
                                    MatRotateZ( a * isoZ  ) * 
                                    MatRotateY( a * M_PI / 4.0 ) *
                                    MatRotateX( a * isoX ) * 
                                    MatRotateZ( b * M_PI * 2 ) *
                                    mesh;

        for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
            Point3DType p0 = transformed.vertices[ t1 ];
            Point3DType p1 = transformed.vertices[ t2 ];
            Point3DType p2 = transformed.vertices[ t3 ];

            RenderTriangleStruct tri{
                .vertices = { p0, p1, p2 },
                .cols = { mesh.vertices[ t1 ].z,
                          mesh.vertices[ t2 ].z, 
                          mesh.vertices[ t3 ].z } }; 
                          
            drawTriangle( tri, img.getView() );
        }

        char buff[1024];
        std::sprintf( buff, "./artifacts/out%03lu.ppm", i );
        std::ofstream file( buff );
        file << img;
    }
    return 0;
}
