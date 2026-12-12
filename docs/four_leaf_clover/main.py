# This expirmeent attempts to approximate PI using a minimoum surface optimization problem!

from common import *
from artifacts import libSrf
import numba
import math
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
SEED = 7801

# Try to force the laplacian to be around 0.8
@numba.cfunc(energySignature)
def energy(x, y, S, Sx, Sy, Sxx, Sxy, Syx, Syy):
    return ( S * Sx + Sxx * Syy + Sy )**2

@numba.cfunc(energySignature)
def constraint0(x, y, S, Sx, Sy, Sxx, Sxy, Syx, Syy):
    return ( S - 1.0 )

@numba.cfunc(energySignature)
def constraint1(x, y, S, Sx, Sy, Sxx, Sxy, Syx, Syy):
    return ( Sx * Sy )


@numba.cfunc(scheduleSignature)
def schedule(currIter, totalIter):
    t = currIter / float(totalIter)
    beta_start = 0.1
    beta_end = 10
    return beta_start * (beta_end / beta_start) ** t

srf = libSrf.LibSrfClass( seed = SEED )


# Four leaf clover!
polyline = []
hole = []

for i in range( 64 ):
    t = i / 64.0 * math.pi * 2

    # Four-leaf clover modulation
    modulation = 1.0 + 0.3 * math.cos(4.0 * t)

    outer_radius = 2.0 * modulation
    inner_radius = 1.0 * modulation

    polyline.append(
        (
            outer_radius * math.cos(t),
            outer_radius * math.sin(t),
            0.0,
        )
    )

    hole.append(
        (
            inner_radius * math.cos(t),
            inner_radius * math.sin(t),
            0.0,
        )
    )

srf.setBoundary(polyline)
srf.addHole(hole, (0.0, 0.0))

srf.setAdaptiveSampling(libSrf.MeshType.Integration, 2, 2 )
srf.setPoissonDiskSampling(
    libSrf.MeshType.Rendering,
    maxDist=0.05,
    maxAttempts=40,
)
srf.prepare( maxQuadTreeDepth = 4 )
srf.setBoundaryConditionLambda( 1.0 )

assert energy.address is not None
srf.setEnergy(energy.address)

assert constraint0.address is not None
srf.addConstraint( 2.0, constraint0.address )

assert constraint1.address is not None
srf.addConstraint( 1.0, constraint1.address )

assert schedule.address is not None
metrics = srf.anneal( schedule.address, 20_000, 180_000 )

plot_metrics(
    metrics,
    output_dir=SCRIPT_DIR,
    seed = SEED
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
