#include "surface.h"
#include "geom.h"

void SurfaceClass::commit( MarkovStateComponent &component,
                           MarkovStateComponent proposal )
{
    auto work = bvh.query( component.influence, proposal.influence );
    std::function< RealType( int ) >
        workFunction = [&]( int idx ) -> RealType {
            auto &p = points[ idx ];
            auto eval0 = component( Point2DType( p.x, p.y ) );
            auto eval1 = proposal( Point2DType( p.x, p.y ) );
            p.S = p.S - eval0.val + eval1.val;
            p.Sx = p.Sx - eval0.grad.x + eval1.grad.x;
            p.Sy = p.Sy - eval0.grad.y + eval1.grad.y;

            p.Sxx = p.Sxx - eval0.hessian[ 0 ] + eval1.hessian[ 0 ];
            p.Sxy = p.Sxy - eval0.hessian[ 1 ] + eval1.hessian[ 1 ];
            p.Syy = p.Syy - eval0.hessian[ 2 ] + eval1.hessian[ 2 ];

            return 0.0; /* Irrelevant here! */
        };

    threadPool.postWork( &work, &workFunction );
    component = proposal;
}

void SurfaceClass::flush()
{
    for ( auto &p : points ) {
        auto val = (*this)( Point2DType( p.x, p.y ) );

        p.S = val.val;
        p.Sx = val.grad.x;
        p.Sy = val.grad.y;

        p.Sxx = val.hessian[ 0 ];
        p.Sxy = val.hessian[ 1 ];
        p.Syy = val.hessian[ 2 ];
    }
}
