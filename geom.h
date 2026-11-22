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
#include "defs.h"

struct Vector2DType {
    RealType x, y;
};

struct Vector3DType {
    RealType x, y, z;
};

using Point2DType = Vector2DType;
using Point3DType = Vector3DType;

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
MatType MatTranslate( const Point3DType &point ); 
MatType MatTranspose( const MatType &mat ); 
MatType MatInvertRotation( const MatType &rotationMatrix );
MatType MatInvertTranslation( const MatType &translationMatrix );
MatType operator*( const MatType &m1, const MatType &m2 );
Point3DType operator*( const MatType &mat, const Point3DType &v );
Vector2DType operator+( const Vector2DType &v1, const Vector2DType &v2 );
Vector2DType operator-( const Vector2DType &v1, const Vector2DType &v2 );
Vector2DType operator*( const Vector2DType &v, RealType s );
Vector2DType operator*( RealType s, const Vector2DType &v );
RealType vector2DdotProduct( const Vector2DType &v0, const Vector2DType &v1 );
RealType vector2Dlen( const Vector2DType &v );

Vector3DType operator+( const Vector3DType &v1, const Vector3DType &v2 );
Vector3DType operator-( const Vector3DType &v1, const Vector3DType &v2 );
Vector3DType operator*( const Vector3DType &v, RealType s );
Vector3DType operator*( RealType s, const Vector3DType &v );

RealType vector3Dlen( const Vector3DType &v );
