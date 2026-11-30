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
#include "curve.h"
#include "defs.h"
#include "surface.h"
#include "integrator.h"

struct annealingMetrics {
    std::vector< RealType > integrals = {};
    std::array< int, 3 > accepeted = { 0, 0, 0 };
    std::array< int, 3 > rejected = { 0, 0, 0 };
};

annealingMetrics annealSurface( const Curve2DQueriesClass &curveQuery,
                    SurfaceClass &surface,
                    const IntegratorClass &integrator,
                    std::size_t burnIn,
                    std::size_t cooling,
                    RealType betaStart,
                    RealType betaEnd );
