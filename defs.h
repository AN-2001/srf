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
static constexpr RealType INFLUENCE_EPS = 1e-8;
static constexpr std::size_t NUM_THREADS = 4;
static constexpr std::size_t QUADRATURE_POINTS_PER_UNIT = 7;
static constexpr std::size_t IMG_WIDTH = 800;
static constexpr std::size_t IMG_HEIGHT = 600;
static constexpr std::size_t METRICS_SAMPLING_FREQ = 1000;
constexpr std::size_t BVH_LEAF_SIZE = 4;
