
#include "geom.h"
#include "defs.h"
#include <cmath>

MatType MatZero()
{
    static constexpr MatType ret = {
        {
            { 0.0, 0.0, 0.0, 0.0 },
            { 0.0, 0.0, 0.0, 0.0 },
            { 0.0, 0.0, 0.0, 0.0 },
            { 0.0, 0.0, 0.0, 0.0 },
        }
    };
    return ret;

}

MatType MatIdentity()
{
    static constexpr MatType ret = {
        {
            { 1.0, 0.0, 0.0, 0.0 },
            { 0.0, 1.0, 0.0, 0.0 },
            { 0.0, 0.0, 1.0, 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatScale( const Point3DType &scalers ) 
{
    const auto &[ a, b, c ] = scalers;
    MatType ret = {
        {
            { a, 0.0, 0.0, 0.0 },
            { 0.0, b, 0.0, 0.0 },
            { 0.0, 0.0, c, 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatScale( RealType s ) 
{
    MatType ret = {
        {
            { s, 0.0, 0.0, 0.0 },
            { 0.0, s, 0.0, 0.0 },
            { 0.0, 0.0, s, 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatTranslate( const Point3DType &point ) 
{
    const auto &[ x, y, z ] = point;
    MatType ret = {
        {
            { 1.0, 0.0, 0.0, x },
            { 0.0, 1.0, 0.0, y },
            { 0.0, 0.0, 1.0, z },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatRotateX( RealType ang )
{
    MatType ret = {
        {
            { 1.0, 0.0, 0.0, 0.0 },
            { 0.0, std::cos( ang ), -std::sin( ang ), 0.0 },
            { 0.0, std::sin( ang ), std::cos( ang ), 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatRotateY( RealType ang )
{
    MatType ret = {
        {
            { std::cos( ang ), 0.0, std::sin( ang ), 0.0 },
            { 0.0, 1.0, 0.0, 0.0 },
            { -std::sin( ang ), 0.0, std::cos( ang ), 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}

MatType MatRotateZ( RealType ang )
{
    MatType ret = {
        {
            { std::cos( ang ), -std::sin( ang ), 0.0, 0.0 },
            { std::sin( ang ), std::cos( ang ), 0.0, 0.0 },
            { 0.0, 0.0, 1.0, 0.0 },
            { 0.0, 0.0, 0.0, 1.0 },
        }
    };
    return ret;
}


MatType MatTranspose( const MatType &mat )
{
    MatType ret;
    for ( std::size_t i = 0; i < 4; ++i )
        for ( std::size_t j = 0; j != i; ++j )
            ret[ i ][ j ] = mat[ j ][ i ];
    return ret;
}

MatType MatInvertRotation( const MatType &rotationMatrix )
{
    return MatTranspose( rotationMatrix );
}

MatType MatInvertTranslation( const MatType &translationMatrix )
{
    MatType ret = MatIdentity();
    ret[ 0 ][ 3 ] = -translationMatrix[ 0 ][ 3 ];
    ret[ 1 ][ 3 ] = -translationMatrix[ 1 ][ 3 ];
    ret[ 2 ][ 3 ] = -translationMatrix[ 2 ][ 3 ];

    return ret;
}

MatType operator*( const MatType &m1, const MatType &m2 ) 
{
    MatType ret = MatZero();
    for ( std::size_t i = 0; i < 4; ++i )
        for ( std::size_t j = 0; j < 4; ++j )
            for ( std::size_t k = 0; k < 4; ++k )
                ret[ i ][ j ] += m1[ i ][ k ] * m2[ k ][ j ];
    return ret;
}

Point3DType operator*( const MatType &mat, const Point3DType &p ) 
{
    Point3DType ret;

    auto &[ x, y, z ] = ret;
    const auto &[ px, py, pz ] = p;

    x = px * mat[ 0 ][ 0 ] + py * mat[ 0 ][ 1 ] + pz * mat[ 0 ][ 2 ] + mat[ 0 ][ 3 ];
    y = px * mat[ 1 ][ 0 ] + py * mat[ 1 ][ 1 ] + pz * mat[ 1 ][ 2 ] + mat[ 1 ][ 3 ];
    z = px * mat[ 2 ][ 0 ] + py * mat[ 2 ][ 1 ] + pz * mat[ 2 ][ 2 ] + mat[ 2 ][ 3 ];

    return ret;
}

Vector2DType operator+( const Vector2DType &v1, const Vector2DType &v2 )
{
    return { v1.x + v2.x, v1.y + v2.y };
}

Vector2DType operator-( const Vector2DType &v1, const Vector2DType &v2 )
{
    return v1 + v2 * -1;
}

Vector2DType operator*( const Vector2DType &v, RealType s )
{
    return { v.x * s, v.y * s };
}

Vector2DType operator*( RealType s, const Vector2DType &v )
{
    return v * s;
}

RealType vector2DdotProduct( const Vector2DType &v0, const Vector2DType &v1 )
{
    return v0.x * v1.x + v0.y * v1.y;
}

RealType vector2Dlen( const Vector2DType &v )
{
    return std::sqrt( vector2DdotProduct( v, v ) );
}

Vector3DType operator+( const Vector3DType &v1, const Vector3DType &v2 )
{
    return { v1.x + v2.x, v1.y + v2.y, v1.z + v2.z };
}

Vector3DType operator-( const Vector3DType &v1, const Vector3DType &v2 )
{
    return v1 + v2 * -1;

}

Vector3DType operator*( const Vector3DType &v, RealType s )
{
    return { v.x * s, v.y * s, v.z * s };
}

Vector3DType operator*( RealType s, const Vector3DType &v )
{
    return v * s;
}

RealType vector3Dlen( const Vector3DType &v )
{
    return std::sqrt( v.x * v.x + v.y * v.y + v.z * v.z );
}
