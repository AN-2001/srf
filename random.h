/******************************************************************************\
*  random.h                                                                    *
*                                                                              *
*  This files handles everything about pRNGs.                                  *
*                                                                              *
*              Written by A.N.                                  11-29-2026     *
*                                                                              *
\******************************************************************************/

#pragma once


#include "defs.h"
#include "geom.h"

Vector2DType uniformAnnulusSampler( RealType r );
RealType uniformUnitIntervalSampler();
Vector2DType uniformUnitCircleSampler();
Vector2DType uniformUnitSquareSampler();
