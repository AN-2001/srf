import artifacts.libSrf as libSrf
import math

<<<<<<< Updated upstream
obj = libSrf.LibSrfClass( 0.1, 0.05, 0.005 )
=======
def ppm_to_png( ppm_file ):
    png_file = os.path.splitext(ppm_file)[0] + ".png"

    with Image.open(ppm_file) as img:
        img.save(png_file, "PNG")

    os.remove(ppm_file)

    return png_file

srf = libSrf.LibSrfClass( 0.1, 0.02, 0.005 )
>>>>>>> Stashed changes

polyline = [
        (  1.0,  1.0, 0.0 ),
        (  1.0, -1.0, 0.0 ),
        ( -1.0, -1.0, 0.0 ),
        ( -1.0,  1.0, 0.0 ),
    ]

<<<<<<< Updated upstream
obj.setBoundary( polyline )
obj.prepare()
=======
hole = [
        (  0.1,  0.1, 0.0 ),
        (  0.1, -0.1, 0.0 ),
        ( -0.1, -0.1, 0.0 ),
        ( -0.1,  0.1, 0.0 ),
]

srf.setBoundary( polyline )
srf.addHole( hole, ( 0.0, 0.0 ) )
srf.prepare()
>>>>>>> Stashed changes

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
        
trans = ( 
        libSrf.MatTranslate( ( 200, 200, 0.0 ) ) @
        libSrf.MatScale( 100 ) # @ 
        # libSrf.MatRotateZ( isoZ  ) @ 
        # libSrf.MatRotateY( math.pi / 4.0 ) @
        # libSrf.MatRotateX( isoX ) 
       )
obj.render( "output.ppm", trans, -1.0, True )
