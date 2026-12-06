/******************************************************************************\
*  integrationThreadPool.h                                                     *
*                                                                              *
*  This file implements a thread pool that's used by the integrator to         *
*  accelerate integration.                                                     *
*                                                                              *
*              Written by A.N.                                  12-03-2026     *
*                                                                              *
\******************************************************************************/

#pragma once


/* The idea is to start N threads, each thread takes up N units of work, curr- */
/* ently only triangle integration is supported.                               */
/* Work is posted via a condition variable, the integrator posts work by send- */
/* ing in a pointer to a vector, each worker uses its ID to figure the units   */
/* of work that it has to perform. Synchronization is performed via simple     */
/* condition variables.                                                        */

#include "defs.h"
#include "quadratureUnits.h"
#include <condition_variable>
#include <cstddef>
#include <functional>
#include <mutex>
#include <thread>


template < std::size_t N >
class IntegrationThreadPool 
{
    private:
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Winterference-size"
#endif
        static constexpr std::size_t CACHE_LINE = std::hardware_destructive_interference_size;
        /* Just a RealType wrapper to prevent false-sharing. */
        struct alignas( CACHE_LINE ) ResultType {
            RealType value;
        };
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif


    std::array< std::thread, N > threads;
    std::array< ResultType, N > results;
    std::mutex mutex;
    std::condition_variable workAvailable;
    std::condition_variable workCompleted;

    std::size_t generation;
    bool stop;
    std::size_t completedWorkers;

    const std::vector< int > *work;
    const std::function< RealType( RealType, RealType, RealType, RealType, RealType ) > *triFunction;
    const std::function< RealType( RealType, RealType, RealType, RealType ) > *lineFunction;

    std::span< RealType > measures;
    QuadratureUnitsClass::NestedPointView points;
    std::span< QuadratureUnitType > types;

    private:

        RealType integrateTriangle(
            int idx,
            const std::function< RealType( RealType, RealType, RealType, RealType, RealType )> &triFunction )
        {
            RealType result = 0.0;
            for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i )  {
                auto point = points[ idx, i ];
                result += point.w * triFunction( point.x, point.y, point.S, point.Sx, point.Sy );
            }

            return measures[ idx ] * result;
        }

        RealType integrateLine(
            int idx,
            const std::function< RealType( RealType , RealType, RealType, RealType )> &lineFunction )
        {
            RealType result = 0.0;
            for ( std::size_t i = 0; i < QUADRATURE_POINTS_PER_UNIT; ++i )  {
                auto point = points[ idx, i ];
                result += point.w * lineFunction( point.x, point.y, point.S, point.constraint );
            }
            return measures[ idx ] * result;
        }

        RealType integrationWorkFunction( std::size_t id )
        {
            std::size_t lastGeneration = 0;
            /* Idea is to wait on the condition variable to get a signal that */
            /* There is work to do, once work is posted, the ID is used to e- */
            /* xtract the work units, integration is performed and the result */
            /* is updated. */
            while ( true ) {
                {
                    std::unique_lock< std::mutex > lock( mutex );
                    workAvailable.wait( lock, [ this, &lastGeneration ]() {
                                return stop || generation != lastGeneration;
                            });
                    if ( stop )
                        return 0.0;
                    lastGeneration = generation;
                }

                std::size_t postedWork = work -> size();
                std::size_t numTriangles = postedWork / N;
                std::size_t startIndex = id * numTriangles;
                std::size_t endIndex = id * numTriangles + numTriangles;
                std::size_t residual = postedWork - numTriangles * N;

                results[ id ].value = 0.0;
                for ( ; startIndex != endIndex; ++startIndex ) {
                    int idx = ( *work )[ startIndex ];
                    if ( types[ idx ] == QuadratureUnitType::TRIANGLE )
                        results[ id ].value += integrateTriangle( idx, *triFunction );
                    else
                        results[ id ].value += integrateLine( idx, *lineFunction );

                }

                if ( residual > id ) { /* If we have residual work for this thread! */
                    int idx = ( *work )[ N * numTriangles + id ];
                    if ( types[ idx ] == QuadratureUnitType::TRIANGLE )
                        results[ id ].value += integrateTriangle( idx, *triFunction );
                    else
                        results[ id ].value += integrateLine( idx, *lineFunction );
                }

                {
                    std::unique_lock< std::mutex > lock( mutex );
                    completedWorkers++;
                    if ( completedWorkers == N )
                        workCompleted.notify_one();
                }

            }
        }
        
    public:

        IntegrationThreadPool( std::span< RealType > measures,
                               QuadratureUnitsClass::NestedPointView points,
                               std::span< QuadratureUnitType > types ) :
            generation( 0 ),
            stop( false ),
            completedWorkers( 0 ),
            work( nullptr ),
            measures( measures ),
            points( points ),
            types( types )
        {
            /* Create N threads while giving each thread its ID. */
            for ( std::size_t i = 0; i < N; ++i )
                threads[ i ] = std::thread(
                        &IntegrationThreadPool::integrationWorkFunction,
                        this,
                        i );
        }

        ~IntegrationThreadPool()
        {
            {
                /* Stop all threads. */
                std::unique_lock< std::mutex > lock( mutex );
                stop = true;
            }
            workAvailable.notify_all();

            /* Join safely! */
            for ( std::size_t i = 0; i < N; ++i )
                threads[ i ].join();
        }
        
        RealType postWork( const std::vector< int > *work,
                           const std::function< RealType( RealType, RealType, RealType, RealType, RealType ) > *triFunction,
                           const std::function< RealType( RealType, RealType, RealType, RealType ) > *lineFunction )
        {
            /* The idea here is to set the work array, and then update the cv. */
            /* This would wake up the workers and they perform the integration.*/
            /* The function then enters a waiting state until all work is done. */
            /* Once its done the values in the results array are added and returned. */
            {
                std::unique_lock< std::mutex > lock( mutex );
                this -> work = work;
                this -> triFunction = triFunction;
                this -> lineFunction = lineFunction;
                this -> completedWorkers = 0;
                this -> generation++;
            }

            workAvailable.notify_all();

            { 
                std::unique_lock< std::mutex > lock( mutex );
                workCompleted.wait( lock, [this]() {
                            return completedWorkers == N;
                        } );
                this -> work = nullptr;
                this -> triFunction = nullptr;
                this -> lineFunction = nullptr;
            }

            RealType res = 0.0;
            for ( std::size_t i = 0; i < N; ++i )
                res += results[ i ].value;
            return res;
        }
};
