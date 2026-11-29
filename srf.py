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


srf = libSrf.LibSrfClass( 0.1, 0.005 )

polyline = []
hole = []

for i in range( 6 ):
    ang = ( i / 6.0 ) * math.pi * 2.0
    polyline.append( ( 2.0 * math.cos( ang ), 2.0 * math.sin( ang ), 0.0 ) )

for i in range( 64 ):
    ang = ( i / 64.0 ) * math.pi * 2.0
    hole.append( ( 0.5 * math.cos( ang ), 0.5 * math.sin( ang ), -1.0 ) )

srf.setBoundary( polyline )
srf.addHole( hole, ( 0.0, 0.0 ) )

srf.setAdaptiveSampling( 4, 4 )

srf.prepare( 8, 0.08 )
transforms = []

for i in range( 100 ):
    t = ( i / 100.0 )
    isoX = math.pi / 4.0;
    isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
    trans = ( 
            libSrf.MatTranslate( ( 400, 300, 0.0 ) ) @
            libSrf.MatScale( 150 ) @ 
            libSrf.MatRotateZ( isoZ  ) @ 
            libSrf.MatRotateY( math.pi / 4.0 ) @
            libSrf.MatRotateX( isoX ) @
            libSrf.MatRotateZ( math.pi * 2.0 * t )
           )
    transforms.append( trans )

srf.render( "output/output%03d.ppm", transforms, -1.0, False )
convert_ppm_to_png( './output' )
