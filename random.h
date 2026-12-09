/******************************************************************************\
*  random.h                                                                    *
*                                                                              *
*  This files handles everything about pRNGs.                                  *
*                                                                              *
*              Written by A.N.                                  11-29-2026     *
*                                                                              *
\******************************************************************************/

#pragma once


#include "defs.h"
#include "geom.h"
#include <cstdint>
#include <cstdio>
#include <random>

class RNGClass {

    private:
        std::mt19937 gen;
        std::uniform_real_distribution< RealType > dist{ 0.0, 1.0 };

    public:
        RNGClass() 
        {
            uint32_t seed = std::random_device()();
            gen = std::mt19937( seed );
            std::fprintf( stderr, "The random seed is %u\n", seed );
        }


        RNGClass( uint32_t seed ) :
            gen( seed )
        {
            std::fprintf( stderr, "The random seed is %u\n", seed );
        }

        /* uniformally sample an annulus around ( 0, 0 ) with inner radius r and outer radius 2r */
        Vector2DType uniformAnnulusSampler( RealType r );

        /* Uniformally sample inside the unit interval. */
        RealType uniformUnitIntervalSampler();

        /* Uniformally sample inside the unit circle. */
        Vector2DType uniformUnitCircleSampler();

        /* Uniformally sample inside the unit square. */
        Vector2DType uniformUnitSquareSampler();

        /* Uniformally samples from 0 up to n, excluding n. */
        std::size_t uniformIntegerSample( std::size_t n );
};
