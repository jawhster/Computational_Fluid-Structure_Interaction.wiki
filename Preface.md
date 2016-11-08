* 3 major challenge areas:
  1. problem formulation
  2. numerical discretization
  3. fluid-structure coupling
* 1. problem formulation
* sets of differential equations and boundary conditions associated with the fluid and structure domains must be satisfied **simultaneously**
  * the domains do not overlap, and are coupled at the fluid-structure interface
  * structure domain: is in motion and known as Lagrangian description of structural motion
  * as the structure moves through space, the shape of the **fluid subdomain** changes to conform to the motion of the structure
    * a) nonmoving-grid and b) moving-grid approaches
*motion of the fluid domain is a function of the unknown structural displacement
* additional challenges in FSI comes from the discretization at the fluid-structure **interface**
  * most flexible option is to have separate fluid and structure discretization for the individual subproblems, which results in **nonmatching** meshes at the interface
  * a simpler option is to have **matching discretizations** at the fluid-structure interface
  * but flexibility becomes increasingly important as the complexity of the fluid-structure interface geometry increases
* remeshing requires the interpolation of the solution from the old mesh to the new one
  * FSI: fluid mechanics mesh quality depends on the unknown structure displacements, and the decision to remesh is made "on the fly"
* strongly-coupled approaches necessitate writing a **fully-integrated FSI-solver," virtually precluding the use of existing fluid and structure solvers
  * strongly-coupled FSI methods:
    1. block-iterative
    2. quasi-direct
    3. direct coupling
      * in all three cases, **iterations are performed within a time step** to simultaneously converge the solutions of all the equations involved