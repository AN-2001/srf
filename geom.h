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

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include "defs.h"

template < std::size_t tag >
struct Vector2DTagType {
    RealType x, y;
};

template < std::size_t tag >
struct Vector2DTagProxyType {
    RealType &x, &y;
    operator Vector2DTagType< tag >() 
    {
        return { x, y };
    }
};

template < std::size_t tag >
struct Vector3DTagType {
    RealType x, y, z;
    constexpr Vector2DTagProxyType< tag > xy() 
    {
        return { x, y };
    }

    constexpr Vector2DTagType< tag > xy() const
    {
        return { x, y };
    }
};

using Vector2DType = Vector2DTagType< 0 >;
using Point2DType = Vector2DTagType< 1 >;
using Vector3DType = Vector3DTagType< 0 >;
using Point3DType = Vector3DTagType< 1 >;

using PointCloudType = std::vector< Point2DType >;

using AABB2DType = std::array< Point2DType, 2 >;
using AABB3DType = std::array< Point3DType, 2 >;
using MatType = std::array< std::array< RealType, 4 >, 4 >;
using HessianType = std::array< std::array< RealType, 2 >, 2 >;

struct CircleType {
    Point2DType center;
    RealType r;
    RealType rr;

    CircleType() = default;

    CircleType( Point2DType center, RealType r ) 
        : center( center ),
          r( r ),
          rr( r * r )
    {}
};

/* Represents a planar segment. */
struct Quad3DType {
    Point3DType topLeft;
    Vector3DType v1, v2;
};

struct Triangle2DType {
    Point2DType p1, p2, p3;
};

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
Point3DType operator*( const MatType &mat, const Point3DType &p );
Vector3DType operator*( const MatType &mat, const Vector3DType &v );
Quad3DType operator*( const MatType &mat, const Quad3DType &quad );

constexpr Vector2DType operator*( const Vector2DType &v, RealType s )
{
    return { v.x * s, v.y * s };
}


constexpr Vector2DType operator*( RealType s, const Vector2DType &v )
{
    return v * s;
}

constexpr Point2DType operator+( const Vector2DType &v, const Point2DType &p )
{
    return { v.x + p.x, p.y + v.y };
}

constexpr Point2DType operator+( const Point2DType &p, const Vector2DType &v )
{
    return { v.x + p.x, p.y + v.y };
}

constexpr Vector2DType operator+( const Vector2DType &v1, const Vector2DType &v2 )
{
    return { v1.x + v2.x, v1.y + v2.y };
}

constexpr Point2DType operator-( const Point2DType &p, const Vector2DType &v )
{
    return p + -1 * v;
}

constexpr Vector2DType operator-( const Vector2DType &v1, const Vector2DType &v2 )
{
    return v1 + -1 * v2;
}

constexpr Vector2DType operator-( const Point2DType &p1, const Point2DType &p2 )
{
    return { p1.x - p2.x, p1.y - p2.y };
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

constexpr Point3DType operator+( const Point3DType &p, const Vector3DType &v )
{
    return { p.x + v.x, p.y + v.y, p.z + v.z };
}

constexpr Point3DType operator+( const Vector3DType &v, const Point3DType &p )
{
    return { p.x + v.x, p.y + v.y, p.z + v.z };
}

constexpr Vector3DType operator-( const Vector3DType &v1, const Vector3DType &v2 )
{
    return v1 + v2 * -1;
}

constexpr Vector3DType operator-( const Point3DType &p1, const Point3DType &p2 )
{
    return { p1.x - p2.x, p1.y - p2.y, p1.z - p2.z };
}

constexpr HessianType operator+( const HessianType &h1, const HessianType &h2 )
{
    HessianType ret;

    ret[ 0 ][ 0 ] = h1[ 0 ][ 0 ] + h2[ 0 ][ 0 ];
    ret[ 0 ][ 1 ] = h1[ 0 ][ 1 ] + h2[ 0 ][ 1 ];
    ret[ 1 ][ 0 ] = h1[ 1 ][ 0 ] + h2[ 1 ][ 0 ];
    ret[ 1 ][ 1 ] = h1[ 1 ][ 1 ] + h2[ 1 ][ 1 ];

    return ret;
}

constexpr HessianType operator*( const HessianType &h1, RealType s )
{
    HessianType ret;

    ret[ 0 ][ 0 ] = h1[ 0 ][ 0 ] * s;
    ret[ 0 ][ 1 ] = h1[ 0 ][ 1 ] * s;
    ret[ 1 ][ 0 ] = h1[ 1 ][ 0 ] * s;
    ret[ 1 ][ 1 ] = h1[ 1 ][ 1 ] * s;

    return ret;
}

constexpr HessianType operator*( RealType s, const HessianType &h1 )
{
    return h1 * s;
}

constexpr RealType vector3DdotProduct( const Vector3DType &v0, const Vector3DType &v1 )
{
    return v0.x * v1.x + v0.y * v1.y + v0.z * v1.z;
}

constexpr RealType vector3Dlen( const Vector3DType &v )
{
    return std::sqrt( vector3DdotProduct( v, v ) );
}

constexpr Vector3DType vector3Dnormalize( const Vector3DType &v )
{
    RealType len = vector3DdotProduct( v, v );
    if ( len < EPS * EPS )
        return { 0.0, 0.0, 0.0 };

    return v * ( 1.0 / len );
}

constexpr RealType computeGaussian( RealType v, RealType mu, RealType sigma )
{
    return std::exp( -( v - mu ) * ( v - mu ) / ( 2 * sigma * sigma ) );
}

constexpr RealType computeGaussianDerivative( RealType v, RealType mu, RealType sigma )
{
    return -( v - mu ) / ( sigma * sigma ) * computeGaussian( v, mu, sigma );
}

constexpr RealType computeGaussian( Point2DType v, Point2DType mu, RealType sigma )
{
    return std::exp( -1 * vector2DdotProduct( v - mu, v - mu ) / ( 2 * sigma * sigma ) );
}

constexpr Vector2DType computeGaussianGrad( Point2DType v, Point2DType mu, RealType sigma )
{
    return -1 * ( v - mu ) * ( 1 / (sigma * sigma ) ) * computeGaussian( v, mu, sigma );
}

constexpr HessianType computeGaussianHessian(
    Point2DType v,
    Point2DType mu,
    RealType sigma
)
{
    const auto d = v - mu;
    const RealType sigma2 = sigma * sigma;
    const RealType sigma4 = sigma2 * sigma2;
    const RealType g = computeGaussian(v, mu, sigma);

    return {{
        {{
            (d.x * d.x / sigma4 - 1 / sigma2) * g,
            (d.x * d.y / sigma4) * g
        }},
        {{
            (d.y * d.x / sigma4) * g,
            (d.y * d.y / sigma4 - 1 / sigma2) * g
        }}
    }};
}

constexpr bool AABB2DPointInside( const AABB2DType &AABB, const Point2DType &point )
{
    /* Points on the north edge or the western edge don't count! */
    return point.x > AABB[ 0 ].x && point.x <= AABB[ 1 ].x &&
           point.y > AABB[ 0 ].y && point.y <= AABB[ 1 ].y;
}

constexpr AABB2DType computeAABB( const CircleType &circ )
{
    return { circ.center + Vector2DType{ -circ.r, -circ.r },
             circ.center + Vector2DType{  circ.r, circ.r } };
}

constexpr AABB2DType computeAABB( const Triangle2DType &triangle )
{
    AABB2DType ret;

    ret[ 0 ].x = std::min( { triangle.p1.x, triangle.p2.x, triangle.p3.x } );
    ret[ 0 ].y = std::min( { triangle.p1.y, triangle.p2.y, triangle.p3.y } );

    ret[ 1 ].x = std::max( { triangle.p1.x, triangle.p2.x, triangle.p3.x } );
    ret[ 1 ].y = std::max( { triangle.p1.y, triangle.p2.y, triangle.p3.y } );

    return ret;
}

constexpr AABB2DType AABB2DUnion( const AABB2DType &AABB1, const AABB2DType &AABB2 )
{
    AABB2DType res;
    res[ 0 ].x = std::min( AABB1[ 0 ].x, AABB2[ 0 ].x );
    res[ 0 ].y = std::min( AABB1[ 0 ].y, AABB2[ 0 ].y );

    res[ 1 ].x = std::max( AABB1[ 1 ].x, AABB2[ 1 ].x );
    res[ 1 ].y = std::max( AABB1[ 1 ].y, AABB2[ 1 ].y );
    return res;
}

constexpr bool AABB2DIntersection( const AABB2DType &box0,
                                   const AABB2DType &box1 )
{
    /* Both intervals must intersect. */
    /* Keep in mind convention is that intervals are given in ( a, b ] convention */
    static constexpr auto
        intervalIntersection = []( RealType a, RealType b,
                                   RealType c, RealType d ) {
            return a < d && c < b;
        };

    return intervalIntersection( box0[ 0 ].x, box0[ 1 ].x,
                                 box1[ 0 ].x, box1[ 1 ].x ) &&
           intervalIntersection( box0[ 0 ].y, box0[ 1 ].y,
                                 box1[ 0 ].y, box1[ 1 ].y );
}

constexpr Quad3DType AABB2DToQuad( const AABB2DType &AABB,
                                   RealType z )
{

    return { Point3DType{ AABB[ 0 ].x, AABB[ 0 ].y, z },
             Vector3DType{ AABB[ 1 ].x - AABB[ 0 ].x, 0.0, 0.0 },
             Vector3DType{ 0.0, AABB[ 1 ].y - AABB[ 0 ].y, 0.0 }, };
}

constexpr bool Point2DInCircle( const Point2DType &p, const CircleType &c ) 
{
    return vector2DdotProduct( p - c.center, p - c.center ) < c.rr;
}

constexpr bool AABB2DLineSegmentIntersection( const AABB2DType &AABB,
                                              const Point2DType &p0,
                                              const Point2DType &p1 )
{
    /* Either endpoint inside means intersection. */
    if ( AABB2DPointInside( AABB, p0 ) ||
         AABB2DPointInside( AABB, p1 ) )
        return true;

    /* Segment direction. */
    const Vector2DType d = p1 - p0;

    /* Parametric interval. */
    RealType tmin = 0;
    RealType tmax = 1;

    /* AABB boundaries. */
    const RealType xmin = AABB[ 0 ].x;
    const RealType xmax = AABB[ 1 ].x;
    const RealType ymin = AABB[ 0 ].y;
    const RealType ymax = AABB[ 1 ].y;

    /* Clip against each boundary. */
    RealType p, q, t;

    /* West. */
    p = -d.x;
    q = p0.x - xmin;

    if ( p == 0 )
    {
        if ( q <= 0 )
            return false;
    }
    else
    {
        t = q / p;

        if ( p < 0 )
            tmin = std::max( tmin, t );
        else
            tmax = std::min( tmax, t );
    }

    if ( tmin > tmax )
        return false;

    /* East. */
    p = d.x;
    q = xmax - p0.x;

    if ( p == 0 )
    {
        if ( q < 0 )
            return false;
    }
    else
    {
        t = q / p;

        if ( p < 0 )
            tmin = std::max( tmin, t );
        else
            tmax = std::min( tmax, t );
    }

    if ( tmin > tmax )
        return false;

    /* South. */
    p = -d.y;
    q = p0.y - ymin;

    if ( p == 0 )
    {
        if ( q <= 0 )
            return false;
    }
    else
    {
        t = q / p;

        if ( p < 0 )
            tmin = std::max( tmin, t );
        else
            tmax = std::min( tmax, t );
    }

    if ( tmin > tmax )
        return false;

    /* North. */
    p = d.y;
    q = ymax - p0.y;

    if ( p == 0 )
    {
        if ( q < 0 )
            return false;
    }
    else
    {
        t = q / p;

        if ( p < 0 )
            tmin = std::max( tmin, t );
        else
            tmax = std::min( tmax, t );
    }

    return tmin <= tmax;
}

constexpr RealType Triangle2DArea( const Triangle2DType &tri ) 
{
    const RealType cross =
        ( tri.p2.x - tri.p1.x ) * ( tri.p3.y - tri.p1.y ) -
        ( tri.p2.y - tri.p1.y ) * ( tri.p3.x - tri.p1.x );

    return 0.5 * std::abs( cross );
}

inline void expandAABB( AABB2DType &AABB, const AABB2DType &other )
{
    AABB = AABB2DUnion( AABB, other );
}

inline void expandAABB( AABB2DType &AABB, const Point2DType &p )
{
    AABB[ 0 ].x = std::min( AABB[ 0 ].x, p.x );
    AABB[ 0 ].y = std::min( AABB[ 0 ].y, p.y );

    AABB[ 1 ].x = std::max( AABB[ 1 ].x, p.x );
    AABB[ 1 ].y = std::max( AABB[ 1 ].y, p.y );
}

inline bool AABB2DCircleIntersection( const AABB2DType &AABB,
                                      const CircleType &circle )
{
    RealType clampX = std::clamp( circle.center.x, AABB[ 0 ].x, AABB[ 1 ].x );
    RealType clampY = std::clamp( circle.center.y, AABB[ 0 ].y, AABB[ 1 ].y );
    return Point2DInCircle( Point2DType( clampX, clampY ), circle );
}
