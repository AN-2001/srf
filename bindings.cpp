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
#include "integrator.h"
#include "mesh.h"
#include "ppm.h"
#include "sampler.h"
#include "surface.h"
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

    Polyline3DType boundary;
    std::vector< Polyline3DType > holes;
    std::vector< Point2DType > pointsInHoles;
    Curve2DQueriesClass query;
    MeshStruct mesh;
    RealType curveSubDivisonMaxDist;
    RealType queryGridSizes;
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
    } samplingConfig;

    private:
        void buildMesh()
        {
            PointCloudType samples;
            switch ( samplingConfig.mode ) {
                case SamplingConfig::POISSON_DISK:
                    samples = poissonDiskSampling( query,
                            samplingConfig.poissonDiskConfig.maxDist,
                            samplingConfig.poissonDiskConfig.maxAttempts );
                    break;
                case SamplingConfig::UNIFORM:
                    samples = uniformSampling( query,
                            samplingConfig.uniformConfig.gridSize );
                    break;
                case SamplingConfig::ADAPTIVE:
                    samples = quadTreeSampling( query,
                            srf,
                            samplingConfig.adaptiveConfig.rowsPerNode,
                            samplingConfig.adaptiveConfig.colsPerNode );
                    break;
            }
            std::cerr << LOG_TAG "Sampled points, number of points = " << samples.size() << ".\n";
            auto &projections = query.getProjections();
            this -> mesh = meshBuild( projections[ 0 ], 
                    samples,
                    [&]( std::size_t id, std::size_t indx ){
                        return query.sampleCurve( id, indx ).z;
                    },
                    { projections.begin() + 1, projections.end() }, pointsInHoles );
            std::cerr << LOG_TAG "Triangulated mesh.\n";
        }

    public:

    SurfaceClass srf;

        LibSrfClass( RealType curveSubDivisonMaxDist = 0.1,
                     RealType queryGridSizes = 0.1 ) :
            curveSubDivisonMaxDist( curveSubDivisonMaxDist ),
            queryGridSizes( queryGridSizes ),
            palette( defaultPalette ),
            samplingConfig( { .mode = SamplingConfig::POISSON_DISK, .poissonDiskConfig = { 0.1, 40 } } )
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

        void prepare( int maxQuadTreeDepth, RealType boundaryBlendingRadius )
        {
            std::vector< Polyline3DType > curves;
            curves.push_back( boundary );
            curves.insert( curves.end(), holes.begin(), holes.end() );
            std::cerr << LOG_TAG "Built query structure.\n";
            query = Curve2DQueriesClass( curves, queryGridSizes, curveSubDivisonMaxDist );
            srf = SurfaceClass( query, maxQuadTreeDepth, boundaryBlendingRadius );
            std::cerr << LOG_TAG "Built surface.\n";
            buildMesh();
            std::cerr << LOG_TAG "Built mesh.\n";
            for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i )
                mesh.vertices[ i ].z = srf( mesh.vertices[ i ].xy() ).value;
        }

        std::tuple< std::vector< RealType >, std::array< int, 3 >, std::array< int, 3 > >
            anneal( EnergyFunctionType energy, std::size_t burnIn, std::size_t cooling, RealType betaStart, RealType betaEnd )
        {
            IntegratorClass integrator( mesh, srf, energy );

            auto ret = annealSurface( query, srf, integrator, burnIn, cooling, betaStart, betaEnd );
            for ( std::size_t i = mesh.boundaryCutoff; i < mesh.vertices.size(); ++i )
                mesh.vertices[ i ].z = srf( mesh.vertices[ i ].xy() ).value;
            std::cerr << LOG_TAG "Annealed surface.\n";
            srf.printStates();
            return { ret.integrals, ret.accepeted, ret.rejected };
        }

        void render( const std::string &file, const MatType &transform, RealType strokeColour = -1, bool drawQuadTree = false )
        {
            PpmImgClass< 600, 800 > img;

            AABB3DType AABB = computeAABB( mesh );

            Point3DType centre = AABB[ 0 ] + ( AABB[ 1 ] - AABB[ 0 ] ) * 0.5; 
            Vector3DType extent = AABB[ 1 ] - AABB[ 0 ];

            auto normalize =
                MatScale( { 4.0 / extent.x, 4.0 / extent.y, 2 / extent.z } ) *
                MatTranslate( { -centre.x, -centre.y, -centre.z } );

            auto finalTransform = transform * normalize;

            MeshStruct transformed = finalTransform * mesh;

            img.setPalette( this -> palette );
            for ( const auto &[ t1, t2, t3 ] : transformed.triangles ) {
                Point3DType p0 = transformed.vertices[ t1 ];
                Point3DType p1 = transformed.vertices[ t2 ];
                Point3DType p2 = transformed.vertices[ t3 ];

                RenderTriangleStruct tri{
                    .vertices = { p0, p1, p2 },
                    .cols = { ( mesh.vertices[ t1 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                              ( mesh.vertices[ t2 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ),
                              ( mesh.vertices[ t3 ].z - AABB[ 0 ].z ) / ( AABB[ 1 ].z - AABB[ 0 ].z ) } };
                drawTriangle( tri, img.getView(), strokeColour );
            }
            if ( drawQuadTree )
                srf.render( img.getView(), finalTransform );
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
        void setPoissonDiskSampling( RealType maxDist, std::size_t maxAttempts )
        {
            samplingConfig.mode = SamplingConfig::POISSON_DISK;
            samplingConfig.poissonDiskConfig.maxDist = maxDist;
            samplingConfig.poissonDiskConfig.maxAttempts = maxAttempts;
        }

        void setUniformSampling( std::size_t gridSize )
        {
            samplingConfig.mode = SamplingConfig::UNIFORM;
            samplingConfig.uniformConfig.gridSize = gridSize;
        }

        void setAdaptiveSampling( std::size_t rowsPerNode, std::size_t colsPerNode )
        {
            samplingConfig.mode = SamplingConfig::ADAPTIVE;
            samplingConfig.adaptiveConfig.rowsPerNode = rowsPerNode;
            samplingConfig.adaptiveConfig.colsPerNode = colsPerNode;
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
                py::init< RealType, RealType >(),
                py::arg( "curveSubDivisonMaxDist" ),
                py::arg( "queryGridSizes" )
        )
        .def(
            "setBoundary",
            &LibSrfClass::setBoundary,
            py::arg( "boundary" ),
            "Sets the boundary of the surface."
        )
        .def(
            "setPalette",
            &LibSrfClass::setPalette,
            py::arg( "palette" ),
            "Sets the colour palette for rendering."
        )
        .def( 
            "addHole",
            &LibSrfClass::addHole,
            py::arg( "hole" ),
            py::arg( "pointInHole" ),
            "Adds a hole curve, the hole curve must be inside the boundary, no checks are provided."
        )
        .def( 
            "prepare",
            &LibSrfClass::prepare,
            py::arg( "maxQuadTreeDepth" ),
            py::arg( "boundaryBlendingRadius" ),
            "Prepare the underlying systems to be able to work with the surface."
        )
        .def(
            "render",
            py::overload_cast< const std::string&, const MatType&, RealType, bool >( &LibSrfClass::render ),
            py::arg( "filename" ),
            py::arg( "transform" ),
            py::arg( "strokeColour" ) = -1,
            py::arg( "drawQuadTree" ) = false,
            "Render a single frame given a transform, only PPM files are currently supported."
        )
        .def(
            "render",
            py::overload_cast< const std::string&, const std::vector< MatType >&, RealType, bool >( &LibSrfClass::render ),
            py::arg( "filename" ),
            py::arg( "transform" ),
            py::arg( "strokeColour" ) = -1,
            py::arg( "drawQuadTree" ) = false,
            "Render multiple frames given a sequence of transforms, numbering is automatic. Only PPMs files are currently supported."
        )
        .def( 
            "setPoissonDiskSampling",
            &LibSrfClass::setPoissonDiskSampling,
            py::arg( "maxDist" ),
            py::arg( "maxAttempts" ),
            "Sets the meshing mode to Poisson disk sampling"
        )
        .def( 
            "setUniformSampling",
            &LibSrfClass::setUniformSampling,
            py::arg( "gridSize" ),
            "Sets the meshing mode to uniform sampling"
        )
        .def( 
            "anneal",
                [](
                    LibSrfClass &self,
                    std::uintptr_t energyFunction,
                    std::size_t burnIn,
                    std::size_t cooling,
                    RealType betaStart,
                    RealType betaEnd
                  ) {
                auto function = reinterpret_cast<EnergyFunctionType>(
                        energyFunction
                        );
                return self.anneal(
                        function,
                        burnIn,
                        cooling,
                        betaStart,
                        betaEnd
                        );
                },
            py::arg( "energyFunction" ),
            py::arg( "burnIn" ) = 1'000'000,
            py::arg( "cooling" ) = 1'000'000,
            py::arg( "betaStart" ) = 1,
            py::arg( "betaEnd" ) = 2000,
            "Anneal the surface to minimize surface area"
        )
        .def( 
            "setAdaptiveSampling",
            &LibSrfClass::setAdaptiveSampling,
            py::arg( "rowsPerNode" ),
            py::arg( "colsPerNode" ),
            "Sets the meshing mode to adaptive sampling" )
        .def_readonly( "surface", &LibSrfClass::srf );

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
    py::class_<SurfaceClass>(m, "SurfaceClass" )
        .def( py::init<>() )
        .def( "__call__", []( SurfaceClass &self, RealType x, RealType y ) {
                auto res = self( Point2DType( x, y ) );
                return py::make_tuple(
                        res.value,
                        py::make_tuple( res.gradient.x, res.gradient.y )
                    );
        });
}
