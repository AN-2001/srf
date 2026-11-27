/******************************************************************************\
*  render.h                                                                    *
*                                                                              *
*  Handles rendering, implements a basic scanline renderer for triangles with  *
*  support for depth and color interpolation. Lines are drawn using a          *
*  standard Bresenham implementation.                                          *
*                                                                              *
*              Written by A.N.                                  11-12-2026     *
*                                                                              *
\******************************************************************************/
#pragma once

#include <vector>
#include "defs.h"
#include "geom.h"
#include "ppm.h"
#include <algorithm>
#include <cmath>
#include <generator>
#include <mdspan>

static constexpr RealType Z_OFFSET = 5e-1;

struct RenderTriangleStruct {
    std::array< Point3DType, 3 > vertices;
    std::array< RealType, 3 > cols;
};

struct RenderQuadStruct {
    /* Convention is counter-clock wise */
    std::array< Point3DType, 4 > vertices;
    std::array< RealType, 4 > cols;
};

std::generator< std::tuple< int, int, RealType, RealType > >
    drawLine( Point3DType p1, Point3DType p2, RealType c1, RealType c2 );

template <typename Extents, typename Layout, typename Accessor>
void drawTriangle( const RenderTriangleStruct &triangle, 
                   std::mdspan< PpmPixelStruct, Extents, Layout, Accessor > imgView,
                   RealType strokeColour = -1,
                   bool fill = true )
{
    int height = imgView.extent( 0 );
    int width = imgView.extent( 1 );
    int minY = height - 1, maxY = 0;
    std::vector< std::pair< std::tuple< int, RealType, RealType >, std::tuple< int, RealType, RealType > > >
        bounds( height, { { width - 1, -1, -INFINITY }, { 0, -1, -INFINITY } } );

    auto drawSingleLine = [&]( int s, int e ) {
        for ( const auto &[ x, y, c, z ] : drawLine( triangle.vertices[ s ], triangle.vertices[ e ],
                                                     triangle.cols[ s ], triangle.cols[ e ] ) ) {
            if ( y < 0 || y >= height ) 
                continue;
            minY = std::min( minY, y );
            maxY = std::max( maxY, y );
            if ( x <= std::get< 0 >( bounds[ y ].first ) )
                bounds[ y ].first = { x, c, z };
            if ( x >= std::get< 0 >( bounds[ y ].second ) )
                bounds[ y ].second = { x, c, z };
            if ( x < 0 || x >= width ) 
                continue;
            if ( strokeColour < 0 ) {
                imgView[ y, x ] = { c, z };
            } else {
                imgView[ y, x ] = { strokeColour, z + Z_OFFSET };
            }
        }

    };

    drawSingleLine( 0, 1 );
    drawSingleLine( 1, 2 );
    drawSingleLine( 2, 0 );
    if ( !fill )
        return;

    minY = std::clamp( minY, 0, height - 1 );
    maxY = std::clamp( maxY, 0, height - 1 );

    for ( int i = minY; i <= maxY; ++i ) {
        auto &[ min, max ] = bounds[ i ];
        auto &[ minX, c1, z1 ] = min;
        auto &[ maxX, c2, z2 ] = max;

        minX = std::clamp( minX, 0, width - 1 );
        maxX = std::clamp( maxX, 0, width - 1 );

        for ( int j = minX; j <= maxX; ++j ) {
            RealType t = maxX == minX ? 0 : RealType( j - minX ) / ( maxX - minX );
            RealType c = c1 * ( 1 - t ) + c2 * t;
            RealType z = z1 * ( 1 - t ) + z2 * t;
            imgView[ i, j ] = { c, z };
        }
    }
}

template <typename Extents, typename Layout, typename Accessor>
void drawQuad( const RenderQuadStruct &quad, 
               std::mdspan< PpmPixelStruct, Extents, Layout, Accessor > imgView,
               RealType strokeColour = -1,
               bool fill = true )
{
    int height = imgView.extent( 0 );
    int width = imgView.extent( 1 );

    auto drawSingleLine = [&]( int s, int e ) {
        for ( const auto &[ x, y, c, z ] : drawLine( quad.vertices[ s ],
                                                     quad.vertices[ e ],
                                                     quad.cols[ s ],
                                                     quad.cols[ e ] ) ) {
            if ( x < 0 || x >= width || y < 0 || y >= height )
                continue;
            if ( strokeColour < 0 ) {
                imgView[ y, x ] = { c, z };
            } else {
                imgView[ y, x ] = { strokeColour, z + Z_OFFSET };
            }
        }
    };

    drawSingleLine( 0, 1 );
    drawSingleLine( 1, 2 );
    drawSingleLine( 2, 3 );
    drawSingleLine( 3, 0 );
    if ( !fill )
        return;

    RenderTriangleStruct tri0 = {
        .vertices = { quad.vertices[ 0 ], quad.vertices[ 1 ], quad.vertices[ 2 ] },
        .cols = { quad.cols[ 0 ], quad.cols[ 1 ], quad.cols[ 2 ] }
    };

    RenderTriangleStruct tri1 = {
        .vertices = { quad.vertices[ 2 ], quad.vertices[ 3 ], quad.vertices[ 0 ] },
        .cols = { quad.cols[ 2 ], quad.cols[ 3 ], quad.cols[ 0 ] }
    };

    drawTriangle( tri0, imgView, -1, false );
    drawTriangle( tri1, imgView, -1, false );
}
