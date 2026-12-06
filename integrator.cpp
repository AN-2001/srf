#include "integrator.h"
#include "triBvh.h"
#include "defs.h"
#include "geom.h"
#include <functional>
#include <vector>

RealType IntegratorClass::integrateEntireDomain() const
{
    std::vector< int > work = bvh.getAll();
    std::function< RealType( RealType, RealType, RealType, RealType, RealType ) >
        workFunction = [&]( RealType x, RealType y,
                            RealType S, RealType Sx, RealType Sy ) -> RealType {
                    return energy( x, y, S, Sx, Sy );
                };
    return threadPool.postWork( &work, &workFunction );
}

RealType IntegratorClass::integrateGivenDomain( const AABB2DType &domain ) const
{
    std::vector< int > work = bvh.query( domain );
    std::function< RealType( RealType, RealType, RealType, RealType, RealType ) >
        workFunction = [&]( RealType x, RealType y,
                            RealType S, RealType Sx, RealType Sy ) -> RealType {
                    return energy( x, y, S, Sx, Sy );
                };
    return threadPool.postWork( &work, &workFunction );
}
