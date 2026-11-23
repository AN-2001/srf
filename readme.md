# Surface optimization via simulated annealing
This project implements surface optimization via simulated annealing
for finding surfaces that minimize energies.

The algorithm receives boundary curves, hole curves, and an annealing configuration as input. And it outputs
a surface that minimizes an energy. Surfaces are represented via hierarchical basis functions 
that are represented by a quad tree. The project also offers mesh building capabilities, currently a grids are built using Poisson point sampling or 
using hexagonal grids. The underlying triangular mesh is built using CDT via the Triangle library.

The project also implements a basic 3D renderer that outputs to PPM files, it also offers an ad-hoc linear algebra library to easily transform
the mesh and any underlying geometric objects.

# Goals
* Add Python bindings.
* Implement the quad-tree and narrow down on the surface representation.
* Build the annealing strategy.

# References
* Triangle by Shewchuck Et Al.
* Poisson point sampling by Brian Bridson.

By A.N.
