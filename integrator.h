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
        const SurfaceClass &surface;
        EnergyFunctionType energy;
        mutable IntegrationThreadPool< 4 > threadPool;
    public:
        IntegratorClass( QuadratureUnitsClass &units,
                         const SurfaceClass &surface,
                         EnergyFunctionType energy )
            : bvh( units.getAABBs(), units.getCentroids() ),
              surface( surface ),
              energy( energy ),
              threadPool( units.getMeasures(), units.getNestedPoints() )
        {}

        [[nodiscard]] RealType integrateEntireDomain() const;
        
        /* Computes the difference of integrals on the surface in the given domain.  */
        /* The way this works is we first compute the surface without the node.      */
        /* Then we calculate the effect of the node and the proposal.                */
        /* Adding the above two to the first computation gives us a before and after */
        /* We can use the above two values to calculate the difference between the   */
        /* two integrals.                                                            */
        [[nodiscard]] RealType integrateDeltaGivenDomain( const AABB2DType &domain,
                                                          const QuadTreeNodeStruct *node,
                                                          const StateComponentStruct &proposal ) const;
};
