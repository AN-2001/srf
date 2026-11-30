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

struct CircleType {
    Point2DType center;
    RealType r;
};

/* Represents a planar segment. */
struct Quad3DType {
    Point3DType topLeft;
    Vector3DType v1, v2;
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

constexpr CircleType circleUnion(const CircleType &c1, const CircleType &c2)
{
    const auto dx = c2.center.x - c1.center.x;
    const auto dy = c2.center.y - c1.center.y;

    const auto d = sqrt( dx * dx + dy * dy );

    // c1 contains c2
    if (d + c2.r <= c1.r)
        return c1;

    // c2 contains c1
    if (d + c1.r <= c2.r)
        return c2;

    // Minimum enclosing circle
    const auto r = (d + c1.r + c2.r) / 2;

    const auto t = (r - c1.r) / d;

    return {
        {
            c1.center.x + t * dx,
            c1.center.y + t * dy
        },
        r
    };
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
    return vector2Dlen( p - c.center ) < c.r;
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

constexpr RealType computeInfluenceRadius(
    RealType coefficient,
    RealType sigma,
    RealType epsilon )
{
    RealType amplitude = std::abs( coefficient );

    if (amplitude <= epsilon)
        return sigma;

    return sigma * std::sqrt(
        2.0 * std::log(amplitude / epsilon)
    );
}
 
