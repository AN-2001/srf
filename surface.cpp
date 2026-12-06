#include "surface.h"
#include "geom.h"

void SurfaceClass::commit( MarkovStateComponent &component,
                           MarkovStateComponent proposal )
{
    AABB2DType combined = AABB2DUnion( computeAABB( component.influence ), computeAABB( proposal.influence ) );
    auto indices = bvh.query( combined );
    for ( auto index : indices )
    {
        auto &p = points[ index ];
        auto eval0 = component( Point2DType( p.x, p.y ) );
        auto eval1 = proposal( Point2DType( p.x, p.y ) );
        p.S = p.S - eval0.val + eval1.val;
        p.Sx = p.Sx - eval0.grad.x + eval1.grad.x;
        p.Sy = p.Sy - eval0.grad.y + eval1.grad.y;
    }

    component = proposal;
}

void SurfaceClass::flush()
{
    for ( auto &p : points ) {
        auto val = (*this)( Point2DType( p.x, p.y ) );
        p.S = val.val;
        p.Sx = val.grad.x;
        p.Sy = val.grad.y;
    }
}
