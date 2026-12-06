/******************************************************************************\
*  quadratureUnits.h                                                           *
*                                                                              *
*  This files implement a structure that organizes quadrature integration      *
*  units.                                                                      *
*                                                                              *
*              Written by A.N.                                  12-05-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include "geom.h"
#include "mesh.h"
#include <mdspan>
#include <span>

static constexpr int QUADRATURE_POINTS_PER_UNIT = 7;

enum class QuadratureUnitType {
    TRIANGLE,
    LINE
};

struct QuadraturePointStruct {
    RealType x, y, w, S, Sx, Sy, constraint;
};

class QuadratureUnitsClass {
    public:
        using NestedPointView = std::mdspan< QuadraturePointStruct, std::extents< std::size_t, std::dynamic_extent, QUADRATURE_POINTS_PER_UNIT > >;

    private:
        std::vector< AABB2DType > AABBs;
        std::vector< Point2DType > centroids;
        std::vector< RealType > measures;
        std::vector< QuadraturePointStruct > points;
        NestedPointView nestedPoints;
        std::vector< QuadratureUnitType > types;

    public:

        QuadratureUnitsClass( const MeshStruct &mesh );
        QuadratureUnitsClass( const QuadratureUnitsClass &other ) = delete;
        QuadratureUnitsClass( QuadratureUnitsClass &&other ) = delete;
        QuadratureUnitsClass operator=( const QuadratureUnitsClass &other ) = delete;
        QuadratureUnitsClass operator=( QuadratureUnitsClass &&other ) = delete;

        inline std::span< QuadraturePointStruct > getFlatPoints()
        {
            return { points.data(), points.size() };
        }

        inline NestedPointView getNestedPoints()
        {
            return nestedPoints;
        }

        inline std::span< AABB2DType > getAABBs()
        {
            return { AABBs.data(), AABBs.size() };
        }

        inline std::span< Point2DType > getCentroids()
        {
            return { centroids.data(), centroids.size() };
        }

        inline std::span< RealType > getMeasures()
        {
            return { measures.data(), measures.size() };
        }

        inline std::span< QuadratureUnitType > getTypes()
        {
            return { types.data(), types.size() };
        }
};
