/******************************************************************************\
*  defs.h                                                                      *
*                                                                              *
*  Contains basic type definitions and constants used throughout the program.  *
*                                                                              *
*              Written by A.N.                                  11-06-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include <cstddef>

using RealType = double;

static constexpr RealType EPS = 1e-9;
static constexpr RealType INFLUENCE_RADIUS = 3.0;
static constexpr std::size_t NUM_THREADS = 8;
static constexpr std::size_t QUADRATURE_POINTS_PER_UNIT = 7;
constexpr std::size_t BVH_LEAF_SIZE = 4;
