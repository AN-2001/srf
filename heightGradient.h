/******************************************************************************\
*  heightGradient.h                                                            *
*                                                                              *
*  This file implements rendering a colour graded height gradient for          *
*  visualization purposes.                                                     *
*                                                                              *
*              Written by A.N.                                  12-10-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include "geom.h"
#include "ppm.h"
#include "render.h"
#include <cstddef>
#include <iomanip>
#include <mdspan>

template < std::size_t imgHeight, std::size_t imgWidth >
class HeightGradient {
    static constexpr RealType MARGIN_X = imgWidth * 0.03;
    static constexpr RealType MARGIN_Y = imgHeight * 0.15;
    static constexpr RealType WIDTH = imgWidth * 0.05;
    static constexpr RealType HEIGHT = imgHeight * 0.6;

    RealType minValue, maxValue;

    Point3DType pos{ imgWidth - MARGIN_X - WIDTH , MARGIN_Y , 500.0 };
    std::string getNumberAsString( RealType num )
    {
        std::ostringstream oss;
        oss << std::scientific << std::setprecision( 4 ) << num;
        return oss.str();
    }

    template <typename Extents, typename Layout, typename Accessor>
    void renderString( std::mdspan< PpmPixelStruct, Extents, Layout, Accessor > imgView,
                       const std::string &str,
                       Point3DType topLeft )
    {
        static constexpr RealType aspectRatio = static_cast< RealType > ( FONT_GYLPH_HEIGHT )  / FONT_GYLPH_WIDTH;
        static constexpr RealType spacing = WIDTH * 0.05;
        Quad3DType quad{ .topLeft = topLeft, .v1 = { WIDTH * 0.15, 0.0 }, .v2 = { 0.0, WIDTH * 0.15 * aspectRatio } };

        for ( std::size_t i = 0; i < str.size(); ++i ) {
            RenderQuadStruct q{
                .vertices = { 
                    Point3DType( quad.topLeft + quad.v1 + quad.v2 ),
                    Point3DType( quad.topLeft + quad.v1 ),
                    Point3DType( quad.topLeft ),
                    Point3DType( quad.topLeft + quad.v2 ),
                }
            };
            drawQuadWithChar( q, str[ i ], imgView ); 
            quad.topLeft.x += spacing + quad.v1.x;
        }
    }

    public:
    HeightGradient( RealType min, RealType max ) :
        minValue( min ), maxValue( max ) {}

    template <typename Extents, typename Layout, typename Accessor>
    void render( std::mdspan< PpmPixelStruct, Extents, Layout, Accessor > imgView )
    {
        RenderQuadStruct quad;

        quad.vertices[ 0 ] = pos + Vector3DType( WIDTH, 0.0, 0.0 );
        quad.vertices[ 1 ] = pos;
        quad.vertices[ 2 ] = pos + Vector3DType( 0.0, HEIGHT, 0.0 );
        quad.vertices[ 3 ] = pos + Vector3DType( WIDTH, HEIGHT, 0.0 );

        quad.cols[ 0 ] = 1.0;
        quad.cols[ 1 ] = 1.0;
        quad.cols[ 2 ] = 0.0;
        quad.cols[ 3 ] = 0.0;
        drawQuad( quad, imgView, 1.0, true );

        auto minStr = getNumberAsString( minValue );
        auto maxStr = getNumberAsString( maxValue );

        renderString( imgView, maxStr, pos + Vector3DType( -WIDTH * 0.6, -HEIGHT * 0.035, 0.0 ) );
        renderString( imgView, minStr, pos + Vector3DType( 0.0, HEIGHT, 0.0 ) + Vector3DType( -WIDTH * 0.6, HEIGHT * 0.015, 0.0 )  );
    }

};
