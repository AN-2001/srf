# Surface optimization via simulated annealing
This project implements surface optimization via simulated annealing
for finding surfaces that minimize energies.

The algorithm receives boundary curves, hole curves, and an annealing configuration as input. And it outputs
a surface that minimizes an energy. Surfaces are represented via hierarchical basis functions 
that are represented by a quad tree. The project also offers mesh building capabilities, currently a grids are built either using Poisson Disk sampling, uniform hexagonal grids, or adaptive quad-tree grids. The underlying triangular mesh is built using CDT via the Triangle library.

The project also implements a basic 3D renderer that outputs to PPM files, it also offers an ad-hoc linear algebra library to easily transform
the mesh and any underlying geometric objects.

# Goals
* Build the annealing strategy.
* Write unit/integration tests.
* Plot graphs for convergence/comparison against known results.
* Provide basic examples.

# References
* Triangle by Shewchuck Et Al.
* Poisson point sampling by Brian Bridson.
* Quadtree implementation inspired by De Berg Et Al.

By A.N.
