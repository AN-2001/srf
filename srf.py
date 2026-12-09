import artifacts.libSrf as libSrf
import math
import os
import glob
import imageio.v2 as imageio
import matplotlib.pyplot as plt
import numba

from numba import types # type: ignore

energySignature = types.float64(
    types.float64,  # x
    types.float64,  # y
    types.float64,  # S
    types.float64,  # Sx
    types.float64,  # Sy
    types.float64,  # Sxx
    types.float64,  # Sxy
    types.float64,  # Syx
    types.float64,  # Syy
)

scheduleSignature = types.float64(
    types.int32,  # currIter
    types.int32,  # totalIter
)

def plot_integrals( integrals, output_file="integrals.png" ):
    fig, ax = plt.subplots( figsize=(12, 5) )

    ax.plot( integrals )

    ax.set_xlabel( "Iteration" )
    ax.set_ylabel( "Surface integral" )
    ax.set_title( "Annealing: Surface Integral" )
    ax.grid( True, alpha=0.3 )

    fig.tight_layout()
    fig.savefig( output_file, dpi=200 )
    plt.close( fig )

def convert_ppm_to_png( input_dir ):
    frames = sorted( glob.glob( os.path.join( input_dir, "output*.ppm" ) ) )

    if not frames:
        raise FileNotFoundError( "No PPM frames found!" )

    for frame in frames:
        output_file = os.path.splitext( frame )[ 0 ] + ".png"

        imageio.imwrite( output_file, imageio.imread( frame ) )
        os.remove( frame )

    print( f"Converted {len( frames )} PPM files to PNG." )
    print( f"Deleted {len( frames )} PPM files." )

@numba.cfunc( energySignature )
def energy( x, y, S, Sx, Sy, Sxx, Sxy, Syx, Syy ):
    return  math.sqrt( 1 + Sx * Sx + Sy * Sy )

@numba.cfunc( scheduleSignature )
def schedule( currIter, totalIter ):
    t = currIter / float( totalIter )
    beta = 0.1 * ( 1 - t ) + 100 * t
    return beta

srf = libSrf.LibSrfClass( seed = 123 )

polyline = []
hole = []

for i in range( 32 ):
    t = ( i / 32.0 )
    polyline.append( ( 2.0 * math.cos( t * math.pi * 2 ),  2.0 * math.sin( t * math.pi * 2 ), 0.0 ) ) 

for i in range( 32 ):
    t = ( i / 32.0 )
    hole.append( ( 0.5 * math.cos( t * math.pi * 2 ),  0.5 * math.sin( t * math.pi * 2 ), 4.0 ) ) 

srf.setBoundary( polyline )
srf.addHole( hole, ( 0.0, 0.0 ) )

srf.setAdaptiveSampling( libSrf.MeshType.Integration, rowsPerNode = 4, colsPerNode = 4 )
srf.setPoissonDiskSampling( libSrf.MeshType.Rendering, maxDist = 0.05, maxAttempts = 40 )

srf.prepare( maxQuadTreeDepth = 2 )

integrals, accepted, rejected = srf.anneal( energy.address, 5_000, 100_000, schedule.address )

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
trans = ( 
        libSrf.MatTranslate( ( 400, 300, 0.0 ) ) @
        libSrf.MatScale( 150 ) @ 
        libSrf.MatRotateZ( isoZ  ) @ 
        libSrf.MatRotateY( math.pi / 4.0 ) @
        libSrf.MatRotateX( isoX )
       )

srf.render( "output/output_ang0.ppm", trans, -1.0, True )
srf.render( "output/output_ang0_wire.ppm", trans, 1.0, True )

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
trans = ( 
        libSrf.MatTranslate( ( 400, 300, 0.0 ) ) @
        libSrf.MatScale( 150 ) 
       )

srf.render( "output/output_ang1.ppm", trans, -1.0, True )
srf.render( "output/output_ang1_wire.ppm", trans, 1.0, True )
convert_ppm_to_png( "output" )

plot_integrals( integrals, "output/integrals.png" )
print( "Rejected Metrics: " + str( rejected ) )
print( "Accepted Metrics: " + str( accepted ) )
