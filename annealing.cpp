#include "annealing.h"
#include "geom.h"
#include "ppm.h"
#include "render.h"
#include "surface.h"
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <random>

using TriangleType = std::array< Point3DType, 3 >;

static inline RealType triangleArea( const TriangleType &tri );

// static void writeOutput( SurfaceStruct &surface ) 
// {
//     static int num = 0;
// 
//     constexpr RealType isoX = M_PI / 4.0;
//     constexpr RealType isoZ = -std::atan( 1.0 / std::sqrt( 2.0 ) );
// 
//     SurfaceStruct transformed = MatTranslate( { 400, 400, 0.0 } ) *
//                                 MatScale( 200 ) *
//                                 MatRotateZ( isoZ ) * 
//                                 MatRotateY( M_PI / 4.0 ) *
//                                 MatRotateX( isoX ) * surface;
//     AABB3DType AABB = computeAABB( surface );
// 
//     PpmImgClass< 800, 800 > img;
//     for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
//         RenderTriangleStruct tri{
//             .vertices = {
//             transformed.vertices[ t1 ],
//             transformed.vertices[ t2 ],
//             transformed.vertices[ t3 ],
//         },
//             .cols = { ( surface.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
//                       ( surface.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) ,
//                       ( surface.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
//         drawTriangle( tri, img.getView() );
//     }
// 
//     char buff[1024];
//     sprintf( buff, "./artifacts/out%05d.ppm", num++ );
//     std::ofstream file( buff );
//     file << img;
// 
// }

void annealSurface( SurfaceStruct &surface, AnnealingConfig config )
{
    std::size_t i;
    std::size_t n = surface.vertices.size();
    std::size_t numIters = config.burnIn + config.cooling;
    // std::size_t itersPerFrame = numIters / config.numFrames;

    RealType beta = config.betaStart;
    AABB3DType AABB = computeAABB( surface );

    RealType len = AABB[1].z - AABB[0].z;

    std::random_device rd{};
    std::mt19937 gen{ rd() };
    std::uniform_real_distribution< RealType > scramblingDist{ AABB[0].z, AABB[1].z };
    std::uniform_int_distribution< std::size_t > vertexPicker{ surface.boundaryCutoff, n - 1 };
    std::normal_distribution< RealType > movingDist{ 0, len * 0.4 };
    std::uniform_real_distribution< RealType > coinToss{ 0, 1 };

    auto calculateAreas = [ &surface ]( std::size_t vertex, RealType height ) -> RealType {
        RealType areas = 0.0;
        for ( const auto &triIdx : surface.vertexMap[ vertex ] ) {
            std::size_t i0 = surface.triangles[ triIdx ][ 0 ];
            std::size_t i1 = surface.triangles[ triIdx ][ 1 ];
            std::size_t i2 = surface.triangles[ triIdx ][ 2 ];

            Point3DType v0 = surface.vertices[ i0 ];
            Point3DType v1 = surface.vertices[ i1 ];
            Point3DType v2 = surface.vertices[ i2 ];

            if ( i0 == vertex ) v0.z = height;
            if ( i1 == vertex ) v1.z = height;
            if ( i2 == vertex ) v2.z = height;

            areas += triangleArea( { v0, v1, v2 } );
        }
        return areas;
    };


    /* First randomize to simulate infinite temperature */
    for ( i = surface.boundaryCutoff; i < n; ++i )
        surface.vertices[ i ].z = scramblingDist( gen );

    for ( i = 0; i < numIters; ++i ) {
        if ( i >= config.burnIn ) {
            RealType t = RealType( i - config.burnIn ) / ( config.cooling - 1 );
            RealType a = 0.4 + ( 0.01 - 0.4 ) * t;
            movingDist = std::normal_distribution< RealType >( 0, len * a );
            beta = config.betaStart * std::pow( config.betaEnd / config.betaStart, t );
            // if ( i % itersPerFrame == 0 ) 
            //     writeOutput( surface );
        }

        std::size_t proposal = vertexPicker( gen );
        Point3DType &vertex = surface.vertices[ proposal ];
        RealType move = vertex.z + movingDist( gen );

        RealType delta = calculateAreas( proposal, move ) - calculateAreas( proposal, vertex.z );
        RealType acceptanceProbability = std::exp( -beta * delta );
        if ( acceptanceProbability > 1 ) 
            vertex.z = move;
        else if ( RealType coin = coinToss( gen ); coin <= acceptanceProbability )
            vertex.z = move;
    }
}

RealType triangleArea(const TriangleType &tri)
{
    const auto &a = tri[0];
    const auto &b = tri[1];
    const auto &c = tri[2];

    const RealType ux = b.x - a.x;
    const RealType uy = b.y - a.y;
    const RealType uz = b.z - a.z;

    const RealType vx = c.x - a.x;
    const RealType vy = c.y - a.y;
    const RealType vz = c.z - a.z;

    const RealType cx = uy * vz - uz * vy;
    const RealType cy = uz * vx - ux * vz;
    const RealType cz = ux * vy - uy * vx;

    return 0.5 * std::sqrt(cx * cx + cy * cy + cz * cz);
}
