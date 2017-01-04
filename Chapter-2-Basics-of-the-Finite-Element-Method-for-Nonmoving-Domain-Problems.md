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
* in FEM, basis functions are not necessarily associated with mesh nodes
* gives following matrix problem: KU = F
* the Bubnov-Galerkin method is well suited for elliptic BVPs that are governed by symmetric operators, which explains its popularity and excellent performance in applications to heat conduction and structural mechanics
* first construct the finite element basis functions for S<sup>h</sup>, N<sub>A</sub>(x), A ∈ η<sup>s</sup>, where η<sup>s</sup> is the index set
  * in most cases, N<sub>A</sub>(x) is associated to its unique mesh node A
* given the basis functions, any finite element function u<sup>h</sup> ∈ S<sup>h</sup> may be represented as:
  * Eq. 2.6 u<sup>h</sup> = v<sup>h</sup> + g<sup>h</sup>
    * where Eq. 2.7 v<sup>h</sup> = Σ<sub>A ∈ (η<sup>s</sup>-η<sup>s</sup><sub>g</sub>)</sub> u<sub>A</sub>N<sub>A</sub>(x)

##2.3 Construction of Finite Element Basis Functions

###2.4.2 Numerical Integration
* we briefly recall the basics of multidimensional Gaussian quadrature, which is the most common numerical integration method in finite elements
* as a rule of thumb, if p is the order of the finite element in a given tensor-product direction, one makes use of p+1 quadrature points in that direction
  * this choice is based on the requirement that mass and stiffness matrices for constant-Jacobian elements with uniform material properties are integrated exactly

* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀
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