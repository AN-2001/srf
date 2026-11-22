#include <cmath>
#include <cstring>

#define TRILIBRARY

#ifndef ANSI_DECLARATORS
#define ANSI_DECLARATORS
#endif

#ifdef SINGLE
#define REAL float
#else /* not SINGLE */
#define REAL double
#endif /* not SINGLE */
#define VOID void

extern "C" {
#include "triangle.h"
}

#include "surface.h"
#include "geom.h"
#include "sampler.h"

#include <vector>

SurfaceStruct buildSurface( const Polyline2DType &boundary,
                            const PointCloudType &pointCloud,
                            std::function< RealType( int, int ) > zAssigner,
                            const std::vector< Polyline2DType > &holes,
                            const std::vector< Point2DType > &pointsInHoles )
{
    int nb = boundary.size();
    for ( const auto &c : holes )
        nb += c.size();
    const int np = static_cast< int >( pointCloud.size() );
    const int n = nb + np;

    triangulateio in{};
    triangulateio out{};

    std::vector< REAL > points( 2 * n );
    std::vector< std::pair< int, int > > markerToIdIdx( nb + 1 );
    std::vector< int > pointMarkers( n );

    auto addPoint = [&points, &pointMarkers, &markerToIdIdx, k = 0]( Point2DType point,
                                                                     bool onBoundary = false,
                                                                     int id = -1,
                                                                     int index = -1 ) mutable {
        points[ 2 * k ] = point.x;
        points[ 2 * k + 1 ] = point.y;
        if ( onBoundary ) {
            pointMarkers[ k ] = k + 1;
            markerToIdIdx[ k ] = { id, index };
        } else {
            pointMarkers[ k ] = 0;
        }
        ++k;
    };

    for ( std::size_t i = 0; i < boundary.size(); ++i )
        addPoint( boundary[ i ], true, 0, i );
    for ( std::size_t i = 0; i < holes.size(); ++i )
        for ( std::size_t j = 0; j < holes[ i ].size(); ++j )
            addPoint( holes[ i ][ j ], true, i + 1, j );

    for ( const auto &p : pointCloud ) 
        addPoint( p );

    in.pointlist = points.data();
    in.pointmarkerlist = pointMarkers.data();
    in.numberofpoints = n;
    in.numberofpointattributes = 0;

    std::vector< int > segments( 2 * nb );
    auto addSegment = [ &segments, offset = 0 ] ( int a, int b ) mutable {
        segments[ offset * 2 ] = a;
        segments[ offset * 2 + 1 ] = b;
        offset++;
    };

    std::size_t k = 0;
    for ( std::size_t i = 0; i < boundary.size(); ++i )
        addSegment( k + i, k + ( i + 1 ) % boundary.size() );
    k += boundary.size();
    for ( std::size_t i = 0; i < holes.size(); ++i ) {
        for ( std::size_t j = 0; j < holes[ i ].size(); ++j )
            addSegment( k + j, k + ( j + 1 ) % holes[ i ].size() );
        k += holes[ i ].size();
    }


    in.segmentlist = segments.data();
    std::vector<int> segmentMarkers(nb, 0);
    in.segmentmarkerlist = segmentMarkers.data();
    in.numberofsegments = nb;
    in.numberofregions = 0;
    in.numberofholes = holes.size();

    std::vector< REAL > inHoles;
    inHoles.reserve( pointsInHoles.size() * 2 );

    for ( const auto &[a, b] : pointsInHoles ) {
        inHoles.emplace_back( a );
        inHoles.emplace_back( b );
    }
    in.holelist = inHoles.data();

    char switches[] = "zpYQ";

    triangulate(switches, &in, &out, nullptr);

    SurfaceStruct surface;

    std::size_t boundarySize = nb;
    std::size_t innerCount = 0;
    std::vector< std::size_t > indexMap( out.numberofpoints, 0 );
    for ( int i = 0; i < out.numberofpoints; ++i ) {
        if ( out.pointmarkerlist[ i ] > 0 ) {
            indexMap[ i ] = out.pointmarkerlist[ i ] - 1;
        } else {
            indexMap[ i ] = boundarySize + innerCount;
            innerCount++;
        }
    }

    surface.boundaryCutoff = boundarySize;
    surface.vertices.resize( out.numberofpoints );
    for ( int i = 0; i < out.numberofpoints; ++i ) {
        surface.vertices[ indexMap[ i ] ].x = out.pointlist[ 2 * i ];
        surface.vertices[ indexMap[ i ] ].y = out.pointlist[ 2 * i + 1 ];

        if ( indexMap[ i ] < surface.boundaryCutoff ) {
            auto &[ id, index ] = markerToIdIdx[ indexMap[ i ] ];
            surface.vertices[ indexMap[ i ] ].z = zAssigner( id, index );
        } else
            surface.vertices[ indexMap[ i ] ].z = 0;
    }

    surface.triangles.reserve( out.numberoftriangles );

    for ( int i = 0; i < out.numberoftriangles; ++i ) {
        const int *t = out.trianglelist + i * out.numberofcorners;
        surface.triangles.push_back({
            static_cast< std::size_t >( indexMap[ t[ 0 ] ] ),
            static_cast< std::size_t >( indexMap[ t[ 1 ] ] ),
            static_cast< std::size_t >( indexMap[ t[ 2 ] ] )
        });
    }

    surface.vertexMap.resize( surface.vertices.size() );

    for ( std::size_t ti = 0; ti < surface.triangles.size(); ++ti )
        for ( std::size_t vi : surface.triangles[ ti ] )
            surface.vertexMap[ vi ].push_back( ti );

    trifree(out.pointlist);
    trifree(out.pointmarkerlist);
    trifree(out.trianglelist);
    trifree(out.segmentlist);
    trifree(out.segmentmarkerlist);

    return surface;
}


AABB3DType computeAABB( const SurfaceStruct &surface )
{
    AABB3DType ret{ { { INFINITY, INFINITY, INFINITY }, { -INFINITY, -INFINITY, -INFINITY } } };
    for ( const auto &p : surface.vertices ) {
        ret[ 0 ].x = std::min( ret[ 0 ].x, p.x );
        ret[ 0 ].y = std::min( ret[ 0 ].y, p.y );
        ret[ 0 ].z = std::min( ret[ 0 ].z, p.z );

        ret[ 1 ].x = std::max( ret[ 1 ].x, p.x );
        ret[ 1 ].y = std::max( ret[ 1 ].y, p.y );
        ret[ 1 ].z = std::max( ret[ 1 ].z, p.z );
    }

    return ret;
}


SurfaceStruct operator*( const MatType &mat, const SurfaceStruct &surface )
{
    SurfaceStruct ret = surface;
    for ( auto &v : ret.vertices )
        v = mat * v;
    return ret;
}
