#include "random.h"
#include <cassert>
#include <cstdio>
#include <random>

// static std::random_device rd{};
static std::mt19937 gen{ [](){
    std::random_device rd{};
    unsigned seed = rd();
    std::fprintf( stderr, "THE SEED IS %u\n", seed );
    return seed;
}()};
static std::uniform_real_distribution< RealType > dist{ 0.0, 1.0 };
static constexpr RealType pi = std::numbers::pi_v< RealType >;

Vector2DType uniformAnnulusSampler( RealType r )
{
    RealType u = dist( gen ),
             v = dist( gen ),
             rho = r * std::sqrt( 1 + 3 * u ),
             theta = v * pi * 2;
    return { rho * cos( theta ), rho * sin( theta ) };
}

RealType uniformUnitIntervalSampler()
{
    return dist( gen );
}

Vector2DType uniformUnitCircleSampler()
{
    RealType u = dist(gen),
             v = dist(gen),
             rho = std::sqrt(u),
             theta = v * pi * 2;

    return { rho * cos(theta), rho * sin(theta) };
}

Vector2DType uniformUnitSquareSampler()
{
    return { dist( gen ), dist( gen ) };
}

std::size_t uniformIntegerSample( std::size_t n )
{
    assert( n > 0 );
    std::uniform_int_distribution< std::size_t > dist( 0, n - 1 );
    return dist( gen );
}
