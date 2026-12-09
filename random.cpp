#include "random.h"
#include <cassert>
#include <cstdio>
#include <random>

static constexpr RealType pi = std::numbers::pi_v< RealType >;

Vector2DType RNGClass::uniformAnnulusSampler( RealType r )
{
    RealType u = dist( gen ),
             v = dist( gen ),
             rho = r * std::sqrt( 1 + 3 * u ),
             theta = v * pi * 2;
    return { rho * cos( theta ), rho * sin( theta ) };
}

RealType RNGClass::uniformUnitIntervalSampler()
{
    return dist( gen );
}

Vector2DType RNGClass::uniformUnitCircleSampler()
{
    RealType u = dist(gen),
             v = dist(gen),
             rho = std::sqrt(u),
             theta = v * pi * 2;

    return { rho * cos(theta), rho * sin(theta) };
}

Vector2DType RNGClass::uniformUnitSquareSampler()
{
    return { dist( gen ), dist( gen ) };
}

std::size_t RNGClass::uniformIntegerSample( std::size_t n )
{
    assert( n > 0 );
    std::uniform_int_distribution< std::size_t > dist( 0, n - 1 );
    return dist( gen );
}
