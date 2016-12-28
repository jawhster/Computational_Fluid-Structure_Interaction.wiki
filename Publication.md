* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀
* Why modified mass matrix physically works?
  * Use a Lagrangian approach, which is typically adopted for structural mechanics, because alternative ALE is used when the motion of the fluid mechanics problem reference domain does not follow the motion of the fluid itself. However, in our case, both the fluid and mechanics problem follow the same motion given a small impulse force for sound synthesis
* 1.2.3 Conservation of Mass
  * Structural density ρ
  * To derive the dependence of the structural density on the structural displacement, we first define the structured mass m as m = ∫<sub>Ωt</sub> ρ dΩt (this allows us to add additional mass proportional to the density?)
  * Assume that the structural mass is conserved at all times dm/dt = 0 (this allows us to keep the same mass for the duration of the sound simulation?)
  * dm/dt = d/dt ∫<sub>Ωt</sub> ρ dΩt = ∫<sub>Ω0</sub> (dρJ/dt) dΩ0 = 0
  * because Ω0 is arbitrary, we can localize the results to any **material point** in the structure as (dρJ/dt)=0
    * this means that product ρJ is only a function of the material point, ρJ = ρJ(X)
  * at t=0 the structure is undeformed, meaning J=1
    * so ρ<sub>0</sub> = ρ<sub>0</sub>(X) to be the structural mass density in the undeformed configuration, we obtain the following point-wise statement of the conservation of mass ρ<sub>0</sub> = ρJ
    * ρ<sub>0</sub> is considered to be known, then structural displacement field J may be used to obtain the density at a material point in the current configuration
    * this relationship ρ<sub>0</sub> = ρJ is known as the Lagrangian description of mass conservation

###1.2.6 Additional Boundary Conditions of Practical Interest
1. follower pressure load
  * structural deformation is driven by the external applied pressure load on (Γ<sub>t</sub>)<sub>h</sub>
2. elastic foundation
  * structure is assumed to be supported by an elastic-foundation
* @? elastic-energy density?
* this choice of the elastic-energy density leads to a linear relationship between the Green-Lagrange strain and the second Piola-Kirchhoff stress S(E) = CE
  * model is only physically valid in the small-strain regime as many materials deviate from a **linear** stress-strain relationship, even for very modest strain levels
* constitutive tensor C may be designed to represent various types of material anisotropy (e.g. composite materials)
  * simplest case is the isotropic material
  * Young's modulus E and Poisson's ratio v
    * κ = λ + (2/3)μ
    * μ = E/2(1+v)
    * λ = vE / (1+v)(1-2v)
      * where μ and λ are the well-known Lame' constants of the linear-elasticity model

##1.3 Governing Equations of Fluid Mechanics in Moving Domains
* the major difference of ALE from the Lagrangian approach, which is typically adapted for structural mechanics, is that the motion of the fluid mechanics problem reference domain does not follow the motion of the fluid itself

#2 Basics of the Finite Element Method for Nonmoving-Domain Problems
* the equations of interest are nonlinear, time-dependent, and are posed on moving spatial domains
* in this chapter, basics of FEM, focusing on nonmoving-domain problems
* Galerkin finite element technique, generally accepted computational methodology in structural mechanics
* we begin the discussion of the FEM method for steady problems

##2.1 Abstract Variational Formulation for Steady Problems
* assume existence of the spatial domain Ω ∈ ℝ<sup>n<sub>sd</sub></sup> and its boundary Γ
* essential boundary conditions:
  * u = g on Γ<sub>g</sub>, ∀ u ∈ S,
  * w = 0 on Γ<sub>g</sub>, ∀ w ∈ V
* boundary value problem (BVP)

##2.2 FEM Applied to Steady Problems
* currently, FEM is accepted to be the most general approximation method for a large class of problems that are governed by partial differential equations posed in complex-geometry configurations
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

#3 Basics of the Isogeometric Analysis (IGA)
* this idea requires a change from the classical FEM to an analysis procedure based on CAD representations
* because NURBS are a CAD standard, representing many years of development, they were the natural starting point for IGA
* subdivision surfaces were quickly adopted by the animation industry; however, they did not enjoy a wide-spread adoption in the CAD industry because they are not compatible with NURBS

##3.1 B-Splines in 1D
* NURBS are built from B-splines
* knot vectors may be uniform or nonuniform, depending on whether the knots are equally spaced or not