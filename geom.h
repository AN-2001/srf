/******************************************************************************\
*  geom.h                                                                      *
*                                                                              *
*  Main geometry library, stores basic definitions such as points, vectors,    *
*  AABBs, and matrices.                                                        *
*  Other files build on this file.                                             *
*                                                                              *
*                                                                              *
*              Written by A.N.                                  11-06-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include <array>
#include <cmath>
#include <vector>
#include "defs.h"

struct Vector2DType {
    RealType x, y;
};

struct Vector2DProxyType {
    RealType &x, &y;
    operator Vector2DType() 
    {
        return { x, y };
    }
};

struct Vector3DType {
    RealType x, y, z;
    constexpr Vector2DProxyType xy() 
    {
        return { x, y };
    }

    constexpr Vector2DType xy() const
    {
        return { x, y };
    }
};

using Point2DType = Vector2DType;
using Point3DType = Vector3DType;

using PointCloudType = std::vector< Point2DType >;

using AABB2DType = std::array< Point2DType, 2 >;
using AABB3DType = std::array< Point3DType, 2 >;
using MatType = std::array< std::array< RealType, 4 >, 4 >;

MatType MatZero();
MatType MatIdentity();
MatType MatScale( const Point3DType &scalers ); 
MatType MatScale( RealType s ); 
MatType MatRotateX( RealType ang );
MatType MatRotateY( RealType ang );
MatType MatRotateZ( RealType ang );
MatType MatReflect( Vector3DType normal ); /* Must be normalized! */
MatType MatTranslate( const Point3DType &point ); 
MatType MatTranspose( const MatType &mat ); 
MatType MatInvertRotation( const MatType &rotationMatrix );
MatType MatInvertTranslation( const MatType &translationMatrix );
MatType operator*( const MatType &m1, const MatType &m2 );
Point3DType operator*( const MatType &mat, const Point3DType &v );

constexpr Vector2DType operator*( const Vector2DType &v, RealType s )
{
    return { v.x * s, v.y * s };
}

constexpr Vector2DType operator*( RealType s, const Vector2DType &v )
{
    return v * s;
}

constexpr Vector2DType operator+( const Vector2DType &v1, const Vector2DType &v2 )
{
    return { v1.x + v2.x, v1.y + v2.y };
}

constexpr Vector2DType operator-( const Vector2DType &v1, const Vector2DType &v2 )
{
    return v1 + -1 * v2;

}

constexpr RealType vector2DdotProduct( const Vector2DType &v0, const Vector2DType &v1 )
{
    return v0.x * v1.x + v0.y * v1.y;
}

constexpr RealType vector2Dlen( const Vector2DType &v )
{
    return std::sqrt( vector2DdotProduct( v, v ) );
}

constexpr Vector3DType operator*( const Vector3DType &v, RealType s )
{
    return { v.x * s, v.y * s, v.z * s };
}

constexpr Vector3DType operator*( RealType s, const Vector3DType &v )
{
    return v * s;
}

constexpr Vector3DType operator+( const Vector3DType &v1, const Vector3DType &v2 )
{
    return { v1.x + v2.x, v1.y + v2.y, v1.z + v2.z };
}

constexpr Vector3DType operator-( const Vector3DType &v1, const Vector3DType &v2 )
{
    return v1 + v2 * -1;
}

constexpr RealType vector3Dlen( const Vector3DType &v )
{
    return std::sqrt( v.x * v.x + v.y * v.y + v.z * v.z );
}

constexpr RealType computeGaussian( RealType v, RealType mu, RealType sigma )
{
    return std::exp( -( v - mu ) * ( v - mu ) / ( 2 * sigma * sigma ) );
}

constexpr RealType computeGaussian( Point2DType v, Point2DType mu, RealType sigma )
{
    return std::exp( -1 * vector2DdotProduct( v - mu, v - mu ) / ( 2 * sigma * sigma ) );
}

constexpr bool AABB2DPointInside( const AABB2DType &AABB, const Point2DType &point )
{
    /* Points on the north edge or the western edge don't count! */
    return point.x > AABB[ 0 ].x && point.x <= AABB[ 1 ].x &&
           point.y > AABB[ 0 ].y && point.y <= AABB[ 1 ].y;
}
