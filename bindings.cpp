/******************************************************************************\
*  bindings.cpp                                                                *
*                                                                              *
*  This file defines the Python interface for the library.                     *
*  It includes a class which helps Python orchestrate operations.              *
*                                                                              *
*              Written by A.N.                                  11-26-2026     *
*                                                                              *
\******************************************************************************/

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py = pybind11;

class SrfClass 
{

    public:
        SrfClass()
        {
            std::printf( "Created object!\n" );
        }

        void hello()
        {
            std::printf( "Hello world!\n" );
        }

};

PYBIND11_MODULE( libSrf, m ) {
    m.doc() = "Stochastic minimal surface optimizer.";

    py::class_<SrfClass>(m, "SrfClass")
        .def( 
                py::init<>()
        )
        .def(
            "hello",
            &SrfClass::hello,
            "Prints hello world!"
        );
}
