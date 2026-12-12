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
#include "random.h"
#include "surface.h"
#include "integrator.h"

using AnnealingScheduleType = RealType (*)(
        int currIteration,
        int totalIterations
);

struct annealingMetricsUnit {
    int iteration;
    RealType beta;
    RealType incrementalIntegral;
    RealType fullIntegral;
    std::array< int, 3 > accepted = { 0, 0, 0 };
    std::array< int, 3 > rejected = { 0, 0, 0 };
    RealType energyValue;
    std::vector< RealType > constraintValue;
    RealType boundaryConditionValue;
};

std::vector< annealingMetricsUnit > annealSurface( RNGClass &rng,
                    SurfaceClass &surface,
                    const IntegratorClass &integrator,
                    std::size_t burnIn,
                    std::size_t cooling,
                    AnnealingScheduleType schedule );
