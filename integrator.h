/******************************************************************************\
*  integrator.h                                                                *
*                                                                              *
*  This file is responsible for defining a numerical integrator over a surface.*
*  The triangular mesh is used to implement triangle quadrature.               *
*  The class takes in references to both objects as it only provides a "view"  *
*  over them.                                                                  *
*                                                                              *
*              Written by A.N.                                  11-30-2026     *
*                                                                              *
\******************************************************************************/

#pragma once

#include "defs.h"
#include "geom.h"
#include "triBvh.h"
#include "threadPool.h"
#include "quadratureUnits.h"
#include "surface.h"

using EnergyFunctionType = RealType (*)(
    RealType x, RealType y,
    RealType S,
    RealType Sx, RealType Sy,
    RealType Sxx, RealType Sxy, RealType Syx, RealType Syy
);

struct ConstraintStruct {
    RealType lambda;
    EnergyFunctionType constraint;
};

struct IntegratorConfig {
    EnergyFunctionType energy;
    RealType boundaryConditionLambda;
    std::vector< ConstraintStruct > constraints;
};

class IntegratorClass
{
    private:
        TriangleBVH bvh;
        IntegratorConfig &config;
        ThreadPool< NUM_THREADS > &threadPool;

        QuadratureUnitsClass::NestedPointView points;
        std::span< RealType > measures;
        std::span< QuadratureUnitType > types;

    public:
        IntegratorClass( QuadratureUnitsClass &units,
                         IntegratorConfig &config,
                         ThreadPool< NUM_THREADS > &pool )
            : bvh( units.getAABBs(), units.getCentroids() ),
              config( config ),
              threadPool( pool ),
              points( units.getNestedPoints() ),
              measures( units.getMeasures() ),
              types( units.getTypes() )
        {}

        [[nodiscard]] RealType integrateEntireDomain() const;
        [[nodiscard]] RealType integrateDeltaGivenDomain( const CircleType &c1, const CircleType &c2,
                                            const MarkovStateComponent &curr,
                                            const MarkovStateComponent &proposed ) const;

        [[nodiscard]] RealType energyIntegral() const;
        [[nodiscard]] std::vector< RealType > constraintIntegrals() const;
        [[nodiscard]] RealType boundaryConditionIntegral() const;
};
