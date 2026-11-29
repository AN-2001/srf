import artifacts.libSrf as libSrf
import math
import os
import glob
import imageio.v2 as imageio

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


srf = libSrf.LibSrfClass( 0.25, 0.005, 0.1 )
# srf.setPalette( [
#         libSrf.RGB(168, 230, 206),
#         libSrf.RGB(220, 237, 194),
#         libSrf.RGB(255, 211, 181),
#         libSrf.RGB(255, 170, 166),
#         libSrf.RGB(255, 140, 148),
#         libSrf.RGB(255, 206, 140),
#         libSrf.RGB(156, 255, 140)
#     ])

polyline = []
hole = []

for i in range( 41 ):
    ang = ( i / 40.0 ) * math.pi * 2.0
    polyline.append( ( 1.2 * math.cos( ang ), 1.2 * math.sin( ang ), 0.1 ) )

srf.setBoundary( polyline )

srf.prepare()

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
trans = ( 
        libSrf.MatTranslate( ( 400, 300, 0.0 ) ) @
        libSrf.MatScale( 150 )  @ 
        libSrf.MatRotateZ( isoZ  ) @ 
        libSrf.MatRotateY( math.pi / 4.0 ) @
        libSrf.MatRotateX( isoX )
       )
srf.render( "output/output.ppm", trans, -1.0, True )
convert_ppm_to_png( './output' )
