import artifacts.libSrf as libSrf
import math

obj = libSrf.LibSrfClass( 0.1, 0.05, 0.005 )

polyline = [
        (  1.0,  1.0, 0.0 ),
        (  1.0, -1.0, 0.0 ),
        ( -1.0, -1.0, 0.0 ),
        ( -1.0,  1.0, 0.0 ),
    ]

obj.setBoundary( polyline )
obj.prepare()

isoX = math.pi / 4.0;
isoZ = -math.atan( 1.0 / math.sqrt( 2.0 ) );
        
trans = ( 
        libSrf.MatTranslate( ( 200, 200, 0.0 ) ) @
        libSrf.MatScale( 100 ) @ 
        libSrf.MatRotateZ( isoZ  ) @ 
        libSrf.MatRotateY( math.pi / 4.0 ) @
        libSrf.MatRotateX( isoX ) 
       )
obj.render( "output.ppm", trans, -1.0, True )
