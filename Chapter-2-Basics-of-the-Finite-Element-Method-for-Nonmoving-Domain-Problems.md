* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀

#2 Basics of the Finite Element Method for Nonmoving-Domain Problems
* the equations of interest are nonlinear, time-dependent, and are posed on moving spatial domains
* in this chapter, basics of FEM, focusing on nonmoving-domain problems
* begin with the Galerkin finite element technique, generally accepted computational methodology in structural mechanics
* in the case of fluids, Galerkin's methods suffer a series of shortcomings, which are addressed by means of stabilized and multiscale finite element methods
  * briefly present these methods for 1) the linear advection-diffusion equation and 2) the Navier-Stokes equations of incompressible flows
* we begin the discussion of the FEM method for steady problems (aka not time-dependent behavior)

##2.1 Abstract Variational Formulation for Steady Problems
* assume existence of the spatial domain Ω ∈ ℝ<sup>n<sub>sd</sub></sup> and its boundary Γ
* essential boundary conditions:
  * Eq. 2.1 u = g on Γ<sub>g</sub>, ∀ u ∈ S,
  * Eq. 2.2 w = 0 on Γ<sub>g</sub>, ∀ w ∈ V
  * where g is a given function
* boundary value problem (BVP)
* in the case of stead problems, Ω and Γ are fixed in space
  * Γ subdivided into two complementary subsets Γ<sub>g</sub> and Γ<sub>h</sub>, essential and natural parts of Γ
* Eq. 2.3 an abstract weak or variational formulation of the boundary value problems (BVP) reads: find u ∈ S, such that ∀ w ∈ V: B(w,u) - F(w) = 0
* Eq. 2.3 with the definition of function sets S and V and boundary conditions 2.1 and 2.2, constitute the weak, or variational, statement of the **continuous** BVP

##2.2 FEM Applied to Steady Problems
* currently, FEM is accepted to be the most general approximation method for a large class of problems that are governed by partial differential equations posed in complex-geometry configurations
* FEM is a collection of procedures to generate approximate solutions to BVPs stated in a weak form as per Eq. 2.3
* Ω<sup>e</sup> domain element and Γ<sub>b</sub> boundary
* my method is applied to spatial domain elements (Ω<sup>e</sup>'s) associated with the boundary (Γ<sub>b</sub>), not just the boundary but the domain, which I believe is correct because Lagrangian conservation of mass m = ∫<sub>Ωt</sub> ρ dΩt
* Ω ~ Ω<sup>h</sup> = U<sub>e=1</sub><sup>n<sub>el</sub></sup>Ω<sup>e</sup> where U<sup>h</sup> is the domain of the finite element problem and subdomains Ω<sup>e</sup>'s are called finite elements
  * n<sub>el</sub> is their total #
  * h refers to representative size (e.g. the diameter) of the finite elements
* @dfn finite element mesh = collection of Ω<sup>e</sup>'s
* Γ ~ Γ<sup>h</sup> = U<sub>b=1</sub><sup>n<sub>eb</sub></sup>Γ<sup>b</sup>
  * where Γ<sup>b</sup>'s are the edges (2D) or faces (3D) of the domain boundary
* given the basis functions, any finite element function u<sup>h</sup> ∈ S<sup>h</sup> may be represented as:
  * Eq. 2.6 u<sup>h</sup> = v<sup>h</sup> + g<sup>h</sup>
    * where Eq. 2.7 v<sup>h</sup> = Σ<sub>A ∈ (η<sup>s</sup>-η<sup>s</sup><sub>g</sub>)</sub> u<sub>A</sub>N<sub>A</sub>(x)
    * where Eq. 2.8 g<sup>h</sup> = Σ<sub>A ∈ (η<sup>s</sup><sub>g</sub>)</sub> g<sub>A</sub>N<sub>A</sub>(x)
  * with additional requirement:
    * Eq. 2.9 v<sup>h</sup> = 0 on Γ<sup>h</sup><sub>g</sub>
    * Eq. 2.10 g<sup>h</sup> = ∏<sup>h</sup><sub>g</sub> on Γ<sup>h</sup><sub>g</sub>
* in FEM, basis functions are not necessarily associated with mesh nodes, could also be associated with element interiors or mesh control points (NURBS and T-spine e.g.)
* u<sub>A</sub>'s in Eq. 2.7 are the unknowns of the finite element problem, aka degrees-of-freedom
* the coefficients g<sub>A</sub>'s are considered known
* the essential boundary conditions are set according to Eq. 2.10, where ∏<sup>h</sup><sub>g</sub> is the interpolation, or projection, of the essential boundary condition g onto the space of finite element functions that are supported on the boundary Γ<sup>h</sup><sub>g</sub>
* gives following matrix problem: KU = F
* the Bubnov-Galerkin method is well suited for elliptic BVPs that are governed by symmetric operators, which explains its popularity and excellent performance in applications to heat conduction and structural mechanics
* first construct the finite element basis functions for S<sup>h</sup>, N<sub>A</sub>(x), A ∈ η<sup>s</sup>, where η<sup>s</sup> is the index set
  * in most cases, N<sub>A</sub>(x) is associated to its unique mesh node A

> the solution field u<sup>h</sup> is obtained by taking a linear combination of u<sub>A</sub>'s and N<sub>A</sub>'s and augmenting it with the boundary condition contribution according to Eqs. 2.6-2.8

* term "Galerkin's method" is synonymous with FEM and is obtained by choosing S<sup>h</sup>CS, V<sup>h</sup>CV and setting η<sup>w</sup> = η<sup>s</sup> - η<sup>s</sup><sub>g</sub>, Q<sub>A</sub>(x) = N<sub>A</sub>(x) ∀ A ∈ η<sup>w</sup>, B<sup>h</sup>(w<sup>h</sup>,u<sup>h</sup>), F<sup>h</sup>(w<sup>h</sup>) = F(w<sup>h</sup>)
  * aka discrete trial and test functions sets are subsets of their continuous counterparts, make use of the same basis functions, and semilinear and linear forms remain unchanged from the continuous case

##2.3 Construction of Finite Element Basis Functions

###2.3.1 Construction of Finite Element Basis Functions
* x(ᶓ) = Σ<sup>n<sub>en</sub></sup><sub>a=1</sub> x<sub>a</sub>N<sub>a</sub>(ᶓ)
  * where x<sub>a</sub>'s are the coordinates of the finite element nodes in the physical space
  * require that N<sub>a</sub>(ᶓ)'s satisfy a **partition of unity** property; therefore, Σ<sup>n<sub>en</sub></sup><sub>a=1</sub> N<sub>a</sub>(ᶓ) = 1
    * that is, the parametric shape functions sum to one at every ᶓ ∈ Ωhat<sup>e</sup>
    * also desirable (but not required) that N<sub>a</sub>(ᶓ)'s satisfy the interpolation property; in this case, x<sub>a</sub>'s coincide with the coordinates of the mesh nodes
* imp: if the element shape functions are constructed to satisfy the interpolation property given by Eq. 2.34, a simple computation yields
  * u<sup>h</sup>(x<sub>a</sub) = Σ<sup>n<sub>en</sub></sup><sub>b=1</sub> u<sub>b</sub>N<sub>b</sub>(x<sub>a</sub>) = Σ<sup>n<sub>en</sub></sup><sub>b=1</sub> u<sub>b</sub>N<sub>b</sub>(ᶓ(x<sub>a</sub>))  = Σ<sup>n<sub>en</sub></sup><sub>b=1</sub> u<sub>b</sub>N<sub>b</sub>(ᶓ<sub>a</sub>) = Σ<sup>n<sub>en</sub></sup><sub>b=1</sub> u<sub>b</sub>δ<sub>ba</sub> = u<sub>a</sub>
    * which implies that the solution coefficients are the nodal values of the solution
    * this property is particularly convenient for setting essential boundary conditions in finite element simulations
* let the finite element solution function take the form u<sup>h</sup>(x) = c<sub>0</sub> + c<sub>1</sub>(x)<sub>1</sub> + c<sub>2</sub>(x)<sub>2</sub> + c<sub>3</sub>(x)<sub>3</sub> where (x)<sub>i</sub> is the ith component of the position vector x and c<sub>0</sub>-c<sub>3</sub> are arbitrary real constants
* ...

###2.3.2 Finite Elements Based on Lagrange Interpolation Functions
* ...

####Triangular Element

####Tetrahedral Element

###2.3.3 Construction of Global Basis Functions
* the global basis functions employed in the simulations are constructed from element-level shape functions
* we denote the global basis functions by N<sub>A</sub>(x), where A ∈ η, the index set of all basis functions defined on Ω<sup>h</sup>
* for each global mesh node A, we find all the elements that share it
  * the union of such elements defines the support of N<sub>A</sub>
  * because only a few elements share a global node A, the support of N<sub>A</sub> is local
* Figure 2.6 illustration of the **continuity** of the global basis functions across **element boundaries**

###2.3.4 Element Matrices and Vectors and their Assembly into the Global Equation System
* A = IEN(a,e) where IEN array
  * a is the local node or shape function #
  * e is the element #
  * A is the corresponding global node or basis function #

* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀, ∏, ᶓ

##2.4 Finite Element Interpolation and Numerical Integration
* conclude with discussion of numerical integration, and in particular, Gaussian quadrature, which is employed in the vast majority of the finite element programs
* the matrix form of the L<sup>2</sup>-projection problem becomes MU=F where:
  * M = [M<sub>AB</sub>], M<sub>AB</sub> = ∫<sub>Ω</sub> N<sub>A</sub>N<sub>B</sub> dΩ
  * F = [F<sub>A</sub>], F<sub>A</sub> = ∫<sub>Ω</sub> N<sub>A</sub>u dΩ
  * A, B ∈ η
* the solution of the matrix problem U = [u<sub>B</sub>] is used to construct ∏<sup>h</sup>u as:
  * Eq. 2.111 ∏<sup>h</sup>u(x) = Σ<sub>A∈η</sub> U<sub>A</sub>N<sub>A</sub>(x)
* we say that a solution to a given finite element formulation is optimally convergent if the error in the finite element solution is reduced at the same rate as the interpolation error

###2.4.2 Numerical Integration
* we briefly recall the basics of multidimensional Gaussian quadrature, which is the most common numerical integration method in finite elements
* as a rule of thumb, if p is the order of the finite element in a given tensor-product direction, one makes use of p+1 quadrature points in that direction
  * this choice is based on the requirement that mass and stiffness matrices for constant-Jacobian elements with uniform material properties are integrated exactly

###2.5.3 Galerkin Formulation of Linear Elastodynamics
* (Eq. 2.163) ∫<sub>Ω</sub> w<sup>h</sup> ⋅ ρ(d<sup>2</sup>y<sup>h</sup>/dt<sup>2</sup>)dΩ + ∫<sub>Ω</sub> ε(w<sup>h</sup>) ⋅ Dε(y<sup>h</sup>)dΩ - ∫<sub>Γ<sub>h</sub></sub> w<sup>h</sup> ⋅ h<sup>h</sup> dΓ - ∫<sub>Ω</sub> w<sup>h</sup> ⋅ ρf<sup>h</sup>dΩ = 0

> matrix form of the Galerkin formulation given by Eq. 2.163 becomes MY'' + KY = F
* where M = [M<sub>AB</sub><sup>ij</sup>] where M<sub>AB</sub><sup>ij</sup> = ∫<sub>Ω</sub> N<sub>A</sub>ρN<sub>B</sub>dΩδ<sub>ij</sub>
  * notice the density term in mass matrix M

* one often needs to consider the structural damping effects
  * therefore, ρd<sup>2</sup>y/dt<sup>2</sup> = ρd<sup>2</sup>y/dt<sup>2</sup> + aρdy/dt
  * MY'' + CY' + KY = F
    * where C is the damping matrix given by C = aM + bK where a and b are the damping parameters
* the linear-elastostatic formulation, which is often of interest in practice, may be obtained by neglecting all the time derivative terms in the developments presented in this section
* where K = [K<sub>AB</sub><sup>ij</sup>] where K<sub>AB</sub><sup>ij</sup> = ∫<sub>Ω</sub> B<sub>A</sub><sup>T</sup>DB<sub>B</sub>dΩe<sub>j</sub>
  * notice no density term in stiffness matrix K
  * damping also affected with mass matrix because C = aM + bK