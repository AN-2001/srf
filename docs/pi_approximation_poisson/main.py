# This expirmeent attempts to approximate PI using a minimoum surface optimization problem!

from common import *
from artifacts import libSrf
import numba
import math
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
SEED = 7801

@numba.cfunc(energySignature)
def energy(x, y, S, Sx, Sy, Sxx, Sxy, Syx, Syy):
    return math.sqrt(1 + Sx * Sx + Sy * Sy)

@numba.cfunc(scheduleSignature)
def schedule(currIter, totalIter):
    t = currIter / float(totalIter)
    beta = 0.1 * (1 - t) + 100 * t
    return beta

srf = libSrf.LibSrfClass( seed = SEED )

polyline = []
for i in range(64):
    t = i / 64.0
    polyline.append(
        (
            math.cos(t * math.pi * 2),
            math.sin(t * math.pi * 2),
            0.0,
        )
    )

srf.setBoundary(polyline)
srf.setPoissonDiskSampling(libSrf.MeshType.Integration, 0.1, 40)
srf.setPoissonDiskSampling(
    libSrf.MeshType.Rendering,
    maxDist=0.05,
    maxAttempts=40,
)
srf.prepare( maxQuadTreeDepth = 2 )
srf.setBoundaryConditionLambda( 1.0 )

assert energy.address is not None
srf.setEnergy(energy.address)

assert schedule.address is not None
metrics = srf.anneal( schedule.address, 50_000, 950_000 )

plot_metrics(
    metrics,
    output_dir=SCRIPT_DIR,
    seed = SEED,
    target = math.pi
)

# Isometric render
isoX = math.pi / 4.0
isoZ = -math.atan(1.0 / math.sqrt(2.0))

trans = (
    libSrf.MatTranslate((400, 300, 0.0))
    @ libSrf.MatScale(150)
    @ libSrf.MatRotateZ(isoZ)
    @ libSrf.MatRotateY(math.pi / 4.0)
    @ libSrf.MatRotateX(isoX)
)

isometric_path = SCRIPT_DIR / "output_isometric.ppm"
isometric_path_wire = SCRIPT_DIR / "output_isometric_wire.ppm"
srf.render( str( isometric_path ), trans, -1.0, False )
srf.render( str( isometric_path_wire ), trans, 1.0, False )

convert_ppm_to_png(str(isometric_path))
convert_ppm_to_png(str(isometric_path_wire))

# Top-down render
trans = libSrf.MatTranslate((400, 300, 0.0)) @ libSrf.MatScale(150)

top_down_path = SCRIPT_DIR / "output_top_down.ppm"
top_down_path_wire = SCRIPT_DIR / "output_top_down_wire.ppm"
srf.render(str(top_down_path), trans, -1.0, False)
srf.render(str(top_down_path_wire), trans, 1.0, False)
convert_ppm_to_png(str(top_down_path))
convert_ppm_to_png(str(top_down_path_wire))
