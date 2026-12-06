/******************************************************************************\
*  bvhDefs.h                                                                   *
*                                                                              *
*  This file contains some common definitions between the BVH implementations. *
*                                                                              *
*              Written by A.N.                                  12-05-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "geom.h"
#include <vector>

constexpr std::size_t BVH_LEAF_SIZE = 4;

struct BVHNode {
    AABB2DType AABB;
    int left, right, leafIndex; /* Indices of left and right children + leafIndex if it's a leaf */
};

struct BVHLeaf {
    std::vector< int >::iterator start, end;
};

/* While we could make the BVH stuff into a class hierarchy, there's literally no point! */
/* We're not making use of polymorphism and the copy paste is minimal!.                  */
