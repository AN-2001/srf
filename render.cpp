#include "render.h"

std::generator< std::tuple< int, int, RealType, RealType > >
    drawLine( Point3DType p1, Point3DType p2, RealType c1, RealType c2 )
{
    auto &[ xd1, yd1, z1 ] = p1;
    auto &[ xd2, yd2, z2 ] = p2;

    int x1 = static_cast< int >( std::floor( xd1 + 0.5 ));
    int y1 = static_cast< int >( std::floor( yd1 + 0.5 ));

    int x2 = static_cast< int >( std::floor( xd2 + 0.5 ));
    int y2 = static_cast< int >( std::floor( yd2 + 0.5 ));

    int dx = std::abs( x2 - x1 );
    int dy = std::abs( y2 - y1 );

    int sx = x1 < x2 ? 1 : -1;
    int sy = y1 < y2 ? 1 : -1;

    int i = 0;
    int steps = std::max( dx, dy );

    if ( steps == 0 ) {
        co_yield { x1, y1, c1, z1 };
        co_return;
    }

    int err = dx - dy;
    while ( true ) {
        RealType t = RealType( i++ ) / steps;
        co_yield { x1, y1, c1 * ( 1 - t ) + c2 * t, z1 * ( 1 - t ) + z2 * t  };

        if ( x1 == x2 && y1 == y2 )
            break;

        int e2 = 2 * err;

        if ( e2 > -dy ) {
            err -= dy;
            x1 += sx;
        }

        if ( e2 < dx ) {
            err += dx;
            y1 += sy;
        }
    }
}
