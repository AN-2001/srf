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
#include "integrationThreadPool.h"
#include "quadratureUnits.h"
#include "surface.h"

using EnergyFunctionType = RealType (*)(
    RealType x,
    RealType y,
    RealType value,
    RealType gx,
    RealType gy
);

class IntegratorClass
{
    private:
        TriangleBVH bvh;
        EnergyFunctionType energy;
        mutable IntegrationThreadPool< 4 > threadPool;
    public:
        IntegratorClass( QuadratureUnitsClass &units,
                         EnergyFunctionType energy )
            : bvh( units.getAABBs(), units.getCentroids() ),
              energy( energy ),
              threadPool( units.getMeasures(), units.getNestedPoints(), units.getTypes() )
        {}

        [[nodiscard]] RealType integrateEntireDomain() const;
        [[nodiscard]] RealType integrateDeltaGivenDomain( const AABB2DType &domain,
                                            const MarkovStateComponent &curr,
                                            const MarkovStateComponent &proposed ) const;
};
