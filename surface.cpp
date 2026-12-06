#include "surface.h"
#include "geom.h"

void SurfaceClass::propose( MarkovStateComponent &component,
                                     MarkovStateComponent proposal )
{
    transactionLog.push( { .type = SurfaceClass::HistoryStruct::stateChange,
                            .ptr = &component,
                            .prevValue = component } );
    AABB2DType combined = AABB2DUnion( computeAABB( component.influence ), computeAABB( proposal.influence ) );
    auto indices = bvh.query( combined );
    for ( auto index : indices )
    {
        auto &p = points[ index ];
        auto eval0 = component( Point2DType( p.x, p.y ) );
        auto eval1 = proposal( Point2DType( p.x, p.y ) );

        transactionLog.push( { .type = SurfaceClass::HistoryStruct::pointChange,
                               .pointIndex = index,
                               .S = p.S,
                               .Sx = p.Sx,
                               .Sy = p.Sy } );

        p.S = p.S - eval0.val + eval1.val;
        p.Sx = p.Sx - eval0.grad.x + eval1.grad.x;
        p.Sy = p.Sy - eval0.grad.y + eval1.grad.y;
    }

    component = proposal;
}

void SurfaceClass::commit()
{
    transactionLog = {};
}

void SurfaceClass::discard()
{
    while ( !transactionLog.empty() )
    {
        auto &prev = transactionLog.top();
        switch ( prev.type ) {
            case SurfaceClass::HistoryStruct::stateChange:
                *prev.ptr = prev.prevValue;
                break;
            case SurfaceClass::HistoryStruct::pointChange:
                points[ prev.pointIndex ].S = prev.S;
                points[ prev.pointIndex ].Sx = prev.Sx;
                points[ prev.pointIndex ].Sy = prev.Sy;
                break;

        }
        transactionLog.pop();
    }
}

void SurfaceClass::flush()
{
    transactionLog = {};
    for ( auto &p : points ) {
        auto val = (*this)( Point2DType( p.x, p.y ) );
        p.S = val.val;
        p.Sx = val.grad.x;
        p.Sy = val.grad.y;
    }
}
