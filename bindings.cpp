/******************************************************************************\
*  bindings.cpp                                                                *
*                                                                              *
*  This file defines the Python interface for the library.                     *
*  It includes a class which helps Python orchestrate operations.              *
*                                                                              *
*              Written by A.N.                                  11-26-2026     *
*                                                                              *
\******************************************************************************/

#include "annealing.h"
#include "curve.h"
#include "defs.h"
#include "geom.h"
#include "heightGradient.h"
#include "integrator.h"
#include "mesh.h"
#include "ppm.h"
#include "random.h"
#include "sampler.h"
#include "surface.h"
#include "render.h"
#include "quadTree.h"
#include "threadPool.h"
#include <cstdint>
#include <fstream>
#include <iostream>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sys/types.h>
#include <vector>
#define LOG_TAG "<LIB_SRF> "
namespace py = pybind11;

class LibSrfClass 
{
    RNGClass rng;
    Polyline3DType boundary;
    std::vector< Polyline3DType > holes;
    std::vector< Point2DType > pointsInHoles;
    Curve2DQueriesClass query;
    QuadTree quadTree;
    MeshStruct integrationMesh, renderingMesh;
    std::array< uint32_t, 7 > palette;

    struct SamplingConfig {
        enum {
            POISSON_DISK,
            UNIFORM,
            ADAPTIVE
        } mode;
        union {
            struct {
                RealType maxDist;
                std::size_t maxAttempts;
            } poissonDiskConfig;
            struct {
                std::size_t gridSize;
            } uniformConfig;
            struct {
                std::size_t rowsPerNode;
                std::size_t colsPerNode;
            } adaptiveConfig;
        };
    } integrationSamplingConfig, renderingSamplingConfig;
    IntegratorConfig integratorConfig;

    private:
        void buildMesh()
        {
            PointCloudType integrationSamples, renderingSamples;
            switch ( integrationSamplingConfig.mode ) {
                case SamplingConfig::POISSON_DISK:
                    integrationSamples = poissonDiskSampling( rng, query,
                            integrationSamplingConfig.poissonDiskConfig.maxDist,
                            integrationSamplingConfig.poissonDiskConfig.maxAttempts );
                    break;
                case SamplingConfig::UNIFORM:
                    integrationSamples = uniformSampling( query,
                            integrationSamplingConfig.uniformConfig.gridSize );
                    break;
                case SamplingConfig::ADAPTIVE:
                    integrationSamples = quadTreeSampling( query,
                            quadTree,
                            integrationSamplingConfig.adaptiveConfig.rowsPerNode,
                            integrationSamplingConfig.adaptiveConfig.colsPerNode );
                    break;
            }


            switch ( renderingSamplingConfig.mode ) {
                case SamplingConfig::POISSON_DISK:
                    renderingSamples = poissonDiskSampling( rng, query,
                            renderingSamplingConfig.poissonDiskConfig.maxDist,
                            renderingSamplingConfig.poissonDiskConfig.maxAttempts );
                    break;
                case SamplingConfig::UNIFORM:
                    renderingSamples = uniformSampling( query,
                            renderingSamplingConfig.uniformConfig.gridSize );
                    break;
                case SamplingConfig::ADAPTIVE:
                    renderingSamples = quadTreeSampling( query,
                            quadTree,
                            renderingSamplingConfig.adaptiveConfig.rowsPerNode,
                            renderingSamplingConfig.adaptiveConfig.colsPerNode );
                    break;
            }

            std::cerr << LOG_TAG "Sampled integration points, number of points = " << integrationSamples.size() << ".\n";
            std::cerr << LOG_TAG "Sampled rendering points, number of points = " << renderingSamples.size() << ".\n";
            auto &projections = query.getProjections();
            this -> integrationMesh = meshBuild( projections[ 0 ], 
                    integrationSamples,
                    [&]( std::size_t id, std::size_t indx ){
                        return query.sampleCurve( id, indx ).z;
                    },
                    { projections.begin() + 1, projections.end() }, pointsInHoles );

            this -> renderingMesh = meshBuild( projections[ 0 ], 
                    renderingSamples,
                    [&]( std::size_t id, std::size_t indx ){
                        return query.sampleCurve( id, indx ).z;
                    },
                    { projections.begin() + 1, projections.end() }, pointsInHoles );
            std::cerr << LOG_TAG "Triangulated meshes.\n";
        }

    public:

        enum class MeshType {
            Integration,
            Rendering
        };

        LibSrfClass() :
            rng(),
            palette( defaultPalette ),
            integrationSamplingConfig( { .mode = SamplingConfig::POISSON_DISK, .poissonDiskConfig = { 0.1, 40 } } ),
            renderingSamplingConfig( { .mode = SamplingConfig::POISSON_DISK, .poissonDiskConfig = { 0.1, 40 } } )
        {
        }

        LibSrfClass( uint32_t seed ) :
            rng( seed ),
            palette( defaultPalette ),
            integrationSamplingConfig( { .mode = SamplingConfig::POISSON_DISK, .poissonDiskConfig = { 0.1, 40 } } ),
            renderingSamplingConfig( { .mode = SamplingConfig::POISSON_DISK, .poissonDiskConfig = { 0.1, 40 } } )
        {
        }

        void setPalette( const std::array< uint32_t, 7 > &palette )
        {
            this -> palette = palette;
        }

        void setBoundary( const Polyline3DType &boundary )
        {
            this -> boundary = boundary;
        }

        void addHole( const Polyline3DType &hole, const Point2DType &pointInHole ) 
        {
            holes.push_back( hole );
            pointsInHoles.push_back( pointInHole );
        }

        void prepare( int maxQuadTreeDepth )
        {
            std::vector< Polyline3DType > curves;
            curves.push_back( boundary );
            curves.insert( curves.end(), holes.begin(), holes.end() );
            std::cerr << LOG_TAG "Built query structure.\n";
            query = Curve2DQueriesClass( curves );
            quadTree = QuadTree( query, maxQuadTreeDepth );
            buildMesh();
            std::cerr << LOG_TAG "Built mesh.\n";
        }

        std::vector< annealingMetricsUnit >
            anneal( AnnealingScheduleType schedule, std::size_t burnIn, std::size_t cooling )
        {
            ThreadPool< NUM_THREADS > threadPool;
            QuadratureUnitsClass units( integrationMesh );
            SurfaceClass srf( rng, units.getFlatPoints(), quadTree, threadPool );
            IntegratorClass integrator( units, integratorConfig, threadPool );
            auto ret = annealSurface( rng, srf, integrator, burnIn, cooling, schedule );
            for ( std::size_t i = 0; i < renderingMesh.vertices.size(); ++i )
                renderingMesh.vertices[ i ].z = srf( renderingMesh.vertices[ i ].xy() ).val;
            std::cerr << LOG_TAG "Annealed surface.\n";
            srf.printStates();
            return ret;
        }

        void render( const std::string &file, const MatType &transform, RealType strokeColour = -1, bool drawQuadTree = false )
        {
            PpmImgClass< IMG_HEIGHT, IMG_WIDTH > img;

            AABB3DType AABB = computeAABB( renderingMesh );

            Point3DType centre = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5; 

            HeightGradient< IMG_HEIGHT, IMG_WIDTH > gradient( AABB[ 0 ].z, AABB[ 1 ].z );

            auto normalize =
                MatTranslate( { -centre.x, -centre.y, -centre.z } );

            auto finalTransform = transform * normalize;

            MeshStruct transformed = finalTransform * renderingMesh;

            img.setPalette( this -> palette );
            for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
                Point3DType p0 = transformed.vertices[ t1 ];
                Point3DType p1 = transformed.vertices[ t2 ];
                Point3DType p2 = transformed.vertices[ t3 ];

                RenderTriangleStruct tri{
                    .vertices = { p0, p1, p2 },
                    .cols = { ( renderingMesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                              ( renderingMesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                              ( renderingMesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
                drawTriangle( tri, img.getView(), strokeColour );
            }
            if ( drawQuadTree )
                quadTree.render( img.getView(), finalTransform );
            gradient.render( img.getView() );

            std::ofstream output( file );
            output << img;
        }

        void render( const std::string &fileFormat, const std::vector< MatType > &frameTransforms ,
                     RealType strokeColour = -1, bool drawQuadTree = false )
        {
            for ( std::size_t i = 0; i < frameTransforms.size(); ++i ) {
                char buff[ 1024 ];
                std::sprintf( buff, fileFormat.c_str(), i );
                render( std::string( buff ), frameTransforms[ i ], strokeColour, drawQuadTree );
            }
        }
        void setPoissonDiskSampling( MeshType mesh, RealType maxDist, std::size_t maxAttempts )
        {
            if ( mesh == MeshType::Integration ) {
                integrationSamplingConfig.mode = SamplingConfig::POISSON_DISK;
                integrationSamplingConfig.poissonDiskConfig.maxDist = maxDist;
                integrationSamplingConfig.poissonDiskConfig.maxAttempts = maxAttempts;
            } else {
                renderingSamplingConfig.mode = SamplingConfig::POISSON_DISK;
                renderingSamplingConfig.poissonDiskConfig.maxDist = maxDist;
                renderingSamplingConfig.poissonDiskConfig.maxAttempts = maxAttempts;
            }
        }

        void setUniformSampling( MeshType mesh, std::size_t gridSize )
        {
            if ( mesh == MeshType::Integration ) {
                integrationSamplingConfig.mode = SamplingConfig::UNIFORM;
                integrationSamplingConfig.uniformConfig.gridSize = gridSize;
            } else {
                renderingSamplingConfig.mode = SamplingConfig::UNIFORM;
                renderingSamplingConfig.uniformConfig.gridSize = gridSize;
            }
        }

        void setAdaptiveSampling( MeshType mesh, std::size_t rowsPerNode, std::size_t colsPerNode )
        {
            if ( mesh == MeshType::Integration ) {
                integrationSamplingConfig.mode = SamplingConfig::ADAPTIVE;
                integrationSamplingConfig.adaptiveConfig.rowsPerNode = rowsPerNode;
                integrationSamplingConfig.adaptiveConfig.colsPerNode = colsPerNode;
            } else {
                renderingSamplingConfig.mode = SamplingConfig::ADAPTIVE;
                renderingSamplingConfig.adaptiveConfig.rowsPerNode = rowsPerNode;
                renderingSamplingConfig.adaptiveConfig.colsPerNode = colsPerNode;
            }
        }

        void setEnergy( EnergyFunctionType energy )
        {
            integratorConfig.energy = energy;
        }

        void addConstraint( RealType lambda, EnergyFunctionType constraint )
        {
            integratorConfig.constraints.emplace_back( lambda, constraint );
        }

        void setBoundaryConditionLambda( RealType lambda )
        {
            integratorConfig.boundaryConditionLambda = lambda;
        }

};

namespace pybind11::detail {

template <>
struct type_caster<Point3DType>
{
    PYBIND11_TYPE_CASTER(Point3DType, const_name("Point3DType"));

    bool load(handle src, bool)
    {
        if (!py::isinstance<py::sequence>(src))
            return false;

        py::sequence seq = py::reinterpret_borrow<py::sequence>(src);

        if (seq.size() != 3)
            return false;

        value = Point3DType{
            py::cast<RealType>(seq[0]),
            py::cast<RealType>(seq[1]),
            py::cast<RealType>(seq[2])
        };

        return true;
    }

    static handle cast(
        const Point3DType& src,
        return_value_policy,
        handle)
    {
        return py::make_tuple(src.x, src.y, src.z).release();
    }
};

template <>
struct type_caster<Point2DType>
{
    PYBIND11_TYPE_CASTER( Point2DType, const_name("Point2DType") );

    bool load(handle src, bool)
    {
        if (!py::isinstance<py::sequence>(src))
            return false;

        py::sequence seq = py::reinterpret_borrow<py::sequence>(src);

        if (seq.size() != 2)
            return false;

        value = Point2DType{
            py::cast<RealType>(seq[0]),
            py::cast<RealType>(seq[1])
        };

        return true;
    }

    static handle cast(
        const Point2DType& src,
        return_value_policy,
        handle)
    {
        return py::make_tuple( src.x, src.y ).release();
    }
};

}

PYBIND11_MAKE_OPAQUE(MatType);
PYBIND11_MODULE( libSrf, m ) {
    m.doc() = "Stochastic minimal surface optimizer.";

    py::class_<LibSrfClass>(m, "LibSrfClass")
        .def( 
                py::init<>()
        )
        .def(
                py::init< uint32_t >(),
                "Constructor that specifies a seed for RNG",
                py::arg( "seed" )
        )
        .def(
            "setBoundary",
            &LibSrfClass::setBoundary,
            "Sets the boundary of the surface.",
            py::arg( "boundary" )
        )
        .def(
            "setPalette",
            &LibSrfClass::setPalette,
            "Sets the colour palette for rendering.",
            py::arg( "palette" )
        )
        .def( 
            "addHole",
            &LibSrfClass::addHole,
            "Adds a hole curve, the hole curve must be inside the boundary, no checks are provided.",
            py::arg( "hole" ),
            py::arg( "pointInHole" )
        )
        .def( 
            "prepare",
            &LibSrfClass::prepare,
            "Prepare the underlying systems to be able to work with the surface.",
            py::arg( "maxQuadTreeDepth" )
        )
        .def(
            "render",
            py::overload_cast< const std::string&, const MatType&, RealType, bool >( &LibSrfClass::render ),
            "Render a single frame given a transform, only PPM files are currently supported.",
            py::arg( "filename" ),
            py::arg( "transform" ),
            py::arg( "strokeColour" ) = -1,
            py::arg( "drawQuadTree" ) = false
        )
        .def(
            "render",
            py::overload_cast< const std::string&, const std::vector< MatType >&, RealType, bool >( &LibSrfClass::render ),
            "Render multiple frames given a sequence of transforms, numbering is automatic. Only PPMs files are currently supported.",
            py::arg( "filename" ),
            py::arg( "transform" ),
            py::arg( "strokeColour" ) = -1,
            py::arg( "drawQuadTree" ) = false
        )
        .def( 
            "setPoissonDiskSampling",
            &LibSrfClass::setPoissonDiskSampling,
            "Sets the meshing mode to Poisson disk sampling",
            py::arg( "meshType" ),
            py::arg( "maxDist" ),
            py::arg( "maxAttempts" )
        )
        .def( 
            "setUniformSampling",
            &LibSrfClass::setUniformSampling,
            "Sets the meshing mode to uniform sampling",
            py::arg( "meshType" ),
            py::arg( "gridSize" )
        )
        .def( 
            "anneal",
                [](
                    LibSrfClass &self,
                    std::uintptr_t schedule,
                    std::size_t burnIn,
                    std::size_t cooling
                  ) {
                    auto scheduleFunc = reinterpret_cast<AnnealingScheduleType>(
                            schedule
                            );
                    return self.anneal( scheduleFunc, burnIn, cooling );
                },
            "Anneal the surface to minimize surface area",
            py::arg( "scheduleFunction" ),
            py::arg( "burnIn" ),
            py::arg( "cooling" ),
            py::call_guard<py::gil_scoped_release>() /* Release the GIL while annealing! */
        )
        .def( 
            "setAdaptiveSampling",
            &LibSrfClass::setAdaptiveSampling,
            "Sets the meshing mode to adaptive sampling",
            py::arg( "meshType" ),
            py::arg( "rowsPerNode" ),
            py::arg( "colsPerNode" ) )
        .def("setEnergy",
         [](LibSrfClass& self, std::uintptr_t energyPtr)
         {
             self.setEnergy(
                 reinterpret_cast<EnergyFunctionType>( energyPtr )
             );
         },
         "Sets the energy function",
         py::arg( "energy" ) )
    .def("addConstraint",
         [](LibSrfClass& self,
            RealType lambda,
            std::uintptr_t constraintPtr)
         {
             self.addConstraint(
                 lambda,
                 reinterpret_cast<EnergyFunctionType>( constraintPtr )
             );
         },
         "Adds a constraint to the optimizer",
         py::arg( "lambda" ),
         py::arg( "constraint" ) )
    .def("setBoundaryConditionLambda",
         &LibSrfClass::setBoundaryConditionLambda,
         "Specefies the boundary condition lambda",
         py::arg( "lambda" ));

    py::enum_<LibSrfClass::MeshType>(m, "MeshType")
    .value("Integration", LibSrfClass::MeshType::Integration)
    .value("Rendering", LibSrfClass::MeshType::Rendering)
    .export_values();

    py::class_<MatType>(m, "MatType")
        .def("__matmul__", [](const MatType& a, const MatType& b)
        {
            return a * b;
        });
    m.def("MatIdentity", &MatIdentity);
    m.def("MatZero", &MatZero);
    m.def("MatScale", py::overload_cast<RealType>(&MatScale));
    m.def("MatRotateX", &MatRotateX);
    m.def("MatRotateY", &MatRotateY);
    m.def("MatRotateZ", &MatRotateZ);
    m.def("MatReflect", &MatReflect);
    m.def("MatInvertRotation", &MatInvertRotation);
    m.def("MatTranslate", &MatTranslate);
    m.def("MatTranspose", &MatTranspose);
    m.def( "RGB", &ColorStruct::RGB );

    py::class_<annealingMetricsUnit>(m, "AnnealingMetricsUnit")
    .def(py::init<>())
    .def_readwrite("iteration",
                   &annealingMetricsUnit::iteration)
    .def_readwrite("beta",
                   &annealingMetricsUnit::beta)
    .def_readwrite("incrementalIntegral",
                   &annealingMetricsUnit::incrementalIntegral)
    .def_readwrite("fullIntegral",
                   &annealingMetricsUnit::fullIntegral)
    .def_readwrite("accepted",
                   &annealingMetricsUnit::accepted)
    .def_readwrite("rejected",
                   &annealingMetricsUnit::rejected)
    .def_readwrite("energyValue",
                   &annealingMetricsUnit::energyValue)
    .def_readwrite("constraintValue",
                   &annealingMetricsUnit::constraintValue)
    .def_readwrite("boundaryConditionValue",
                   &annealingMetricsUnit::boundaryConditionValue);
}
