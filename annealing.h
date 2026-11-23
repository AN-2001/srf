/******************************************************************************\
*  annealing.h                                                                 *
*                                                                              *
*  Implements simulated annealing on a surface. Defines an annealing config    *
*  struct.                                                                     *
*  Currently it optimizes for surface area, in the future it'll take in an     *
*  arbtirary energy function + constraints and perform constrained simulated   *
*  annealing.                                                                  *
*                                                                              *
*              Written by A.N.                                  11-12-2026     *
*                                                                              *
\******************************************************************************/

#pragma once
#include "defs.h"
#include "mesh.h"

struct AnnealingConfig {
    std::size_t burnIn = 1'000'000;
    std::size_t cooling = 1'000'000;
    std::size_t numFrames = 200;
    RealType betaStart = 1;
    RealType betaEnd = 2000;
};

void annealSurface( MeshStruct &surface, AnnealingConfig config = {} );
