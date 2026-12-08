# Surface optimization via Simulated Annealing
An application of simulated annealing to optimize energies over height functions.

This project achieves surface optimization by representing surfaces as a sum of Gaussians over 
a triangulated domain. The user input consists of a geometry specification and energy specification.

The geometry specification is given by a boundary curve and an energy curve, and a choice of point sampling algorithm.
The following algorithms are supported:
* Uniform Sampling over a hexagonal grid
* Poisson Disk sampling 
* Quad tree based adaptive sampling

The points are sampled and points outside the domain are pruned away. Once a point cloud is computed a Constrained
Delaunay Triangulation is calculated using Shewchuck's Triangle library. The triangulation preserves boundary and hole edges. 

Surfaces are represented as a finite of Gaussian functions, each function is specified by a 3 tuple consisting of:
* Its coefficient
* Its mean
* Its standard deviation


The Nx4 matrix consisting of all tuples fully describes our optimization space, the Annealer's goal is to find the optimal
Nx4 configuration to minimize the input energy.

Gaussian's get truncated using an "influence radius" which is derived using its state.

Numerical integration is implemented via Gaussian Quadrature, quadrature is implemented for both triangles and lines. 

The following data structures were used to accelerate the integration and surface sampling routines during the annealing loop:
* A line and triangle BVH to accelerate look up of relevant integration units.
* A point BVH to accelerate look up of points inside an influence radius for sampling.

The following quantities are sampled from the surface:
* Value
* Gradient
* Hessian

Samples are cached inside of each quadrature point, the annealing routine merely uses the point BVH to update said cache.

To further accelerate annealing, a threadpool was implemented, the threads are kept alive while the annealing process is running and
they get scheduled work using a fair work division algorithm.

Surfaces implement a transaction interface, after a proposal gets tested it either gets committed or discarded using standard transaction parameters.

Constraints are provided as integration "penalties", the engine itself provides line integral constraints for the provided boundary conditions.

In addition to the optimization system, a simple 3D rasterizer was implemented using the Bresenham algorithm, the renderer is capable of redering:
* Quads
* Triangles
* Lines

Only orthographic projection is supported, and the user may provide an arbitrary linear transformation ( or a sequence of them for animation ) to be applied.

Finally, to make the API simple to use, Python bindings are provided via the PyBind11 library.

Examples and a project report can be find in the project directory, analysis of the results will follow.

# Goals
* Write unit/integration tests.
* Plot graphs for convergence/comparison against known results.
* Provide basic examples.
* Performance optimization, profile using gprof and other profilers, and focus on reorganizing the quadrature point struct. Look into using SIMD during integration and sampling!

# References
* Triangle by Shewchuck Et Al.
* Poisson point sampling by Brian Bridson.
* Quadtree implementation inspired by De Berg Et Al.

By A.N.
