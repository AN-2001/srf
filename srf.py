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

srf.setPalette([
    libSrf.RGB( 35,  45,  65),  # Deep navy
    libSrf.RGB( 55,  95, 125),  # Slate blue
    libSrf.RGB( 65, 145, 155),  # Scientific teal
    libSrf.RGB(105, 165, 135),  # Muted green
    libSrf.RGB(205, 165,  95),  # Warm amber
    libSrf.RGB(195, 115,  95),  # Muted coral
    libSrf.RGB(155, 125, 175)   # Soft violet
])

polyline = []
hole = []

for i in range( 256 ):
    ang = (i / 256.0) * math.pi * 2.0
    r = 2.0 + 0.18 * math.cos(5.0 * ang) + 0.08 * math.sin(3.0 * ang)
    polyline.append((
        r * math.cos(ang),
        r * math.sin(ang),
        0.0
    ))

# for i in range( 64 ):
#     ang = ( i / 64.0 ) * math.pi * 2.0
#     hole.append( ( 0.5 * math.cos( ang ), 0.5 * math.sin( ang ), 0.25 ) )

srf.setBoundary( polyline )
# srf.addHole( hole, ( 0.0, 0.0 ) )

srf.setPoissonDiskSampling( 0.01, 40 )

srf.prepare( 3, 0.1 )

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
trans = ( 
        libSrf.MatTranslate( ( 400, 300, 0.0 ) ) @
        libSrf.MatScale( 150 ) @ 
         libSrf.MatRotateZ( isoZ  ) @ 
         libSrf.MatRotateY( math.pi / 4.0 ) @
         libSrf.MatRotateX( isoX )
       )

srf.render( "output/output.ppm", trans, -1.0, True )
convert_ppm_to_png( './output' )
