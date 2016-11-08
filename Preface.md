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
* in this book, fluid mechanics modeling is restricted to incompressible flows (i.e. material density is constant throughout the liquid)
* IGA = Isogeometric Analysis
  * based on non-Uniform Rational B-Splines (NURBS)
* ALE = Arbitrary Lagrangian-Eulerian
* Thomas J.R. Hughes recently has applied his expertise to develop customized models of blood flow for patients using their individual imaging records such as CT scans and MRIs
* in this book, the FEM and Isogeometric Analysis (IGA) are employed for the discretization of the fluid and structural mechanics equations
  * IGA is a newly developed computational method
1. Chapter 1: boundary value problems are stated
2. Chapter 2: basics of the finite element method (FEM)
3. Chapter 3: basic concepts of IGA are presented
  * focused on IGA based on non-Uniform Rational B-Splines (NURBS)
  * the standard mesh update strategy, which is based on the equations of linear elastostatics driven by the time-dependent displacement of the fluid mechanics domain boundary
4. Chapter 4:
5. Chapter 5: requirement of matching interface discretization is removed...
6. Chapter 6: include FSI coupling techniques, matrix free computation techniques, segregated linear equation solvers, and preconditioning strategies
  * chapter concludes with an FSI contact algorithm
7. Chapter 7: cases in real world applications
8. Chapter 8: applications by the authors