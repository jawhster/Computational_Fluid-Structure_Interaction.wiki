* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀
* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀
* Why modified mass matrix physically works?
  * Use a Lagrangian approach, which is typically adopted for structural mechanics, because alternative ALE is used when the motion of the fluid mechanics problem reference domain does not follow the motion of the fluid itself. However, in our case, both the fluid and mechanics problem follow the same motion given a small impulse force for sound synthesis

##1.1 Governing Equations of Fluid Mechanics
###1.1.1 Strong Form Navier-Stokes Equation of Incompressible Flows
* let Ω<sub>t</sub> ∈ ℝ<sup>n<sub>sd</sub></sup>, n<sub>sd</sub> = 2,3 be spatial fluid mechanics domain with boundary Γ<sub>t</sub> at time t ∈ (0,T)
* subscript t indicates time-dependent
* Navier-Stokes equation (conservative form)
  * ∂(ρu)/∂t + ∇ ⋅ (ρu ⊗ u - σ) - ρf = 0 (local balance of linear momentum)
    * ⊗ is the tensor product; e.g. {1, 2, 3, 4} ⊗ {1, 1, 2} = {{1, 1, 2}, {2, 2, 4}, {3, 3, 6}, {4, 4, 8}}
    * ρ = density (later we will see p = pressure)
    * u = velocity
    * f = external force (per unit mass)
    * ∇ = the gradient w/r/t the spatial coordinates x
    * ∂/∂t = the time derivative that is taken holding x fixed
    * σ = stress tensor = σ(u,ρ) = -pI + 2με(u)
      * p = pressure
      * I = identity tensor
      * μ = dynamic viscosity
      * ε(u) = strain-rate tensor = 1/2 (∇u + ∇u<sup>T</sup>)
  * ∇ ⋅ u = 0 (local balance of mass)
    * u<sub>n</sub> = u ⋅ n
    * τ = σn - (σn ⋅ n)n
* momentum equation (convective form) can also be written as
  * ρ ( ∂u/∂t + ∇ ⋅ (u ⊗ u) - f ) - ∇ ⋅ σ = 0
  * given conservation of mass ∇ ⋅ u = 0, then can write ρ ( ∂u/∂t + u ⋅ ∇u  - f ) - ∇ ⋅ σ = 0
* Navier-Stokes equations can further be simplified by using the incompressibility constraint in the viscous part of the stress tensor
  * ∇ ⋅ σ(u,p) = -∇p + μΔu which leads to
  * ρ ( ∂u/∂t + u ⋅ ∇u  - f ) + ∇p - μΔu = 0
* denote differentiation by a comma, 
  * u<sub>i,j</sub> = ∂u<sub>i</sub>/∂x<sub>j</sub> = u<sub>i,x<sub>j</sub></sub>
  * u<sub>i,jj</sub> = u<sub>i,11</sub> + u<sub>i,22</sub> + u<sub>i,33</sub> = ∂<sup>2</sup>u<sub>i</sub>/∂x<sub>1</sub><sup>2</sup> + ∂<sup>2</sup>u<sub>i</sub>/∂x<sub>2</sub><sup>2</sup> + ∂<sup>2</sup>u<sub>i</sub>/∂x<sub>3</sub><sup>2</sup>
* therefore, Navier-Stokes
  * ρ ( u<sub>i,t</sub> + u<sub>j</sub>u<sub>i,j</sub> - f<sub>i</sub> ) - σ<sub>ij,j</sub> = 0
  * u<sub>i,i</sub> = 0
    * where σ<sub>ij,j</sub> = -pδ<sub>ij</sub> + 2με<sub>ij</sub>
    * where ε<sub>ij</sub> = 1/2 (u<sub>i,j</sub> + u<sub>j,i</sub>)
    * where δ<sub>ij</sub> is the Kronecker delta (i.e. δ<sub>ij</sub>=1 if i=j and δ<sub>ij</sub> = 0 if i != j)
* σ<sub>ij</sub>
  * 1st index (e.g. i): indicates direction in which the stress is acting
  * 2nd index (e.g. j): indicates stress is acting on a plane normal to the x<sub>j</sub> axis
  * Cauchy stress is symmetric, which implies σ<sub>ij</sub> = σ<sub>ji</sub>
* gradient of a vector field = ∇a = ∂a/∂x = (∂a<sub>i</sub>/∂x<sub>j</sub>) e<sub>i</sub> ⊗ e<sub>j</sub>
* divergence of a tensor is represented as ∇ ⋅ A = (∂A<sub>ij</sub>/∂x<sub>j</sub>) e<sub>i</sub>
  * in special case, A = a ⊗ b
  * ∇ ⋅ (a ⊗ b) = ( ∂(a<sub>i</sub>b<sub>j</sub>)/∂x<sub>j</sub> ) e<sub>i</sub>
  * advective term b ⋅ ∇a = b<sub>j</sub> (∂a<sub>i</sub>/∂x<sub>j</sub>) e<sub>i</sub>

###boundary conditions
* on the spatial boundary, either have kinematic or traction boundary conditions
* @dfn kinematic boundary condition (aka essential or Dirichlet): u<sub>i</sub> = g<sub>i</sub> on (Γ<sub>t</sub>)<sub>g<sub>i</sub></sub>
* @dfn traction boundary condition (aka natural or Neumann): σ<sub>ij</sub>n<sub>j</sub> = h<sub>i</sub> on (Γ<sub>t</sub>)<sub>h<sub>i</sub></sub>
  * where n unit outward normal vector
  * g<sub>i</sub> and h<sub>i</sub> are unit given functions
* incompressibility constraint: ∫<sub>Γ<sub>t</sub></sub> g ⋅ n dΓ = * ∫<sub>Γ<sub>t</sub></sub> g<sub>i</sub>n<sub>i</sub> dΓ = 0
  * this is often the source of difficulty for FSI coupling in the case of flows in enclosed domains

###1.1.2 Model Differential Equations
* 2 important special cases of Navier-Stokes equations are the Stokes and Euler equations of incompressible flows

###Stokes
* **Stokes** equations neglecting convective terms
  * ρ ( ∂u/∂t - f) - ∇ ⋅ σ = 0
  * ∇ ⋅ u = 0
  * used for describing very slow, "creeping" flows
  * linear w/r/t velocity and pressure while Navier-Stokes equations are not

###Euler
* @dfn viscosity = sticky/thick
* @dfn inviscid = having no or negligible viscosity
* **Euler** equation corresponds to inviscid flows described by
  * ρ ( ∂u/∂t + u ⋅ ∇u - f) - ∇p = 0
  * ∇ ⋅ u = 0
  * retain the quadratic nonlinearity of the convective term
* advection-diffusion equation = ∂φ/∂t + u ⋅ ∇φ - vΔφ - f = 0 where v = μ/ρ is the kinematic viscosity
  * this equation is often employed as a starting point for the development of numerical formulations in fluid mechanics

###1.1.3 Nondimensional Equations and Numbers
* u = u*U where u* is the nondimensional flow velocity
* ∇ = ∇*1/L where ∇* is the nondimensional gradient operator
* Δ = ∇ ⋅ ∇ = (1/L<sup>2</sup>) (∇*) ⋅ (∇*) = (1/L<sup>2</sup>)Δ* where Δ* is the nondimensional Laplace operator
* assuming zero forcing for advection-diffusion equation
  * U/L (u* ⋅ ∇*)φ - v/L<sup>2</sup>(Δ*)φ = 0
  * (u* ⋅ ∇*)φ - 1/Pe (Δ*)φ = 0 where Pe = UL/V is the Peclet number

> for large Pe, advection dominates; for small Pe, diffusion dominates

* same analysis for Navier-Stokes equations, we obtain analog of Pe, which is Reynolds number Re = UL/v = ρUL/μ
  * limit Re -> 0 yields the Stokes flow

###1.1.4 Some Specific Boundary Conditions
###Solid surface
* convenient to split velocity vector into its normal and tangential components
  * u<sub>n</sub> = u ⋅ n, u<sub>t<sub>1</sub></sub> = u ⋅ t<sub>1</sub>, u<sub>t<sub>2</sub></sub> = u ⋅ t<sub>2</sub>
* independent of whether the flow is viscous or inviscid, the no-penetration boundary condition becomes u<sub>n</sub> = g<sub>n</sub> where g<sub>n</sub> = normal velocity of the solid surface
* in case of viscous flows, u<sub>t<sub>1</sub></sub> = g<sub>t<sub>1</sub></sub> and u<sub>t<sub>2</sub></sub> = g<sub>t<sub>2</sub></sub> where g<sub>t</sub>'s are the tangential of the solid surface
  * this results in the so-called no-slip boundary condition

###Free surface
###External boundaries
* computing the flow over an object placed in a free stream
* at the later boundaries **zero normal velocity** and **zero tangential traction** are prescribed u ⋅ n = 0, t<sub>1</sub> ⋅ σn = 0, t<sub>2</sub> ⋅ σn = 0

####Wikipedia
* @dfn elastostatics = study of linear elasticity under the conditions of equilibrium, in which all forces on the elastic body sum to zero, and the displacements are not a function of time
* @dfn elastodynamics = study of elastic waves and involves linear elasticity with variation in time
  * to model wave propagation in layered media
  * @dfn elastic wave = type of mechanical wave that propagates in elastic or viscoelastic materials
* the wave equation of elastodynamics is simply the equilibrium equation of elastostatics with an additional inertial term: σ<sub>ji</sub> + F<sub>i</sub> = ρu<sub>i</sub>'' = ρd<sub>tt</sub>u<sub>i</sub>
* @dfn viscous = having a thick, sticky consistency between solid and liquid, high viscosity
* @dfn inviscid = having no or negligible viscosity
* @dfn integration by parts
  * ∫u dv = uv - ∫v du
  * if an integral is too "difficult," applying the method of integration by parts will transform this integral (left-hand side of equation, ∫u dv) into the difference of the product of two functions and a new "easier" integration (right-hand side of equation uv - ∫v du)

###1.1.5 Weak Form of the Navier-Stokes Equations
* weak form of the Navier-Stokes equations: find u ∈ ∫u and p ∈ ∫S<sub>p</sub>, such that ∀ w ∈ V<sub>u</sub> and q ∈ V<sub>p</sub>:
  * Eq. 1.65 ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρ (du/dt + u ⋅ ∇u - f) dΩ + ∫<sub>Ω<sub>t</sub></sub> ε(w): σ(u,p) dΩ - ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ + ∫<sub>Ω<sub>t</sub></sub> q∇ ⋅ u dΩ = 0
  * this is starting point for finite element formulations of fluid mechanics problem

##1.2 Governing Equations of Structural Mechanics
* the equations are derived on the basis of 3D continuum modeling

###1.2.1 Kinematics
* Ω<sub>0</sub> ∈ ℝ<sup>n<sub>sd</sub></sup> be the material domain of a structure in the reference configuration
* Γ<sub>0</sub> be its boundary
  * assume reference configuration coincides with configuration of structure taken at t=0
* X be coordinates of initial or reference configuration
* y be displacement with respect to the initial configuration
* x(X,t) = X + y(X,t)
  * x be coordinates of the current configuration
* velocity of structure u = dy/dt
* acceleration of structure a = d<sup>2</sup>y/dt<sup>2</sup>
* d/dt will denote the total time derivative, or time derivative taken holding the material coordinates X fixed
* deformation gradient F = dx/dX = I + dy/dX
* Cauchy-Green deformation tensor C = F<sup>T</sup>F
* Green-Lagrange strain tensor E = 1/2(C - I)
* determinant of the deformation gradient = det(F) = J
* upper case indices (e.g. I, J, K) refer to the **reference** configuration
* lower case indices (e.g. i, j, k) refer to the **current** configuration
* the summation convention applies to the upper- and lower-case indices separately, and all indices take on the values 1, ..., n<sub>sd</sub>
* F<sub>iI</sub> = dx<sub>i</sub>/dX<sub>i</sub> = δ<sub>iI</sub> + dy<sub>i</sub>/dX<sub>I</sub>
* C<sub>IJ</sub> = F<sub>iI</sub>F<sub>iJ</sub>
* E<sub>IJ</sub> = 1/2(C<sub>IJ</sub> - δ<sub>IJ</sub>)

###1.2.2 Principle of Virtual Work and Variational Formulation of Structural Mechanics
* the starting point for the structural mechanics formulation is the **principle of virtual work**
  * δW = δW<sub>int</sub> + δW<sub>ext</sub> = 0
  * where W, W<sub>int</sub>, W<sub>ext</sub> are total, internal, and external work
  * δ denotes their variation with respect to the **virtual displacements** W
* given the structural displacement y, δW is computed by taking the directional derivative of W as:
  * δW = (d/dε)W(y+εw) |<sub>ε=0</sub>
* δW<sub>ext</sub> = ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρ (f-a) dΩ + ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ
  * δW<sub>ext</sub> includes virtual work done by the inertial and body forces and surface tractions
  * ρ is the mass density of the structure in the current configuration
  * w is arbitrary
  * f is the body force per unit mass
  * h is the external traction vector applied on the subset (Γ<sub>t</sub>)<sub>h</sub> of the total boundary Γ<sub>t</sub>
* δW<sub>int</sub> = -∫<sub>Ω<sub>0</sub></sub> δE : S dΩ
  * virtual work done by internal stresses 
  * S is the 2nd Piola-Kirchhoff stress tensor, which is symmetric and work conjugate to E
  * although S **cannot** be measured experimentally, it plays a prominent role in constitutive modeling of materials
  * δE (aka virtual strain) is the variation of the Green-Lagrange strain tensor
* variational formulation of the structural mechanics problems: find the structural displacement y ∈ S<sub>y</sub>, such that ∀ w ∈ V<sub>y</sub>
  * ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρa dΩ + ∫<sub>Ω<sub>0</sub></sub> δE : S dΩ - ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρf dΩ - ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ = 0
    * S<sub>y</sub> and V<sub>y</sub> are the trial and test functions for the structural mechanics problem
    * S<sub>y</sub> = {y| y(⋅,t) ∈ (H'(Ω<sub>t</sub>))<sup>n<sub>sd</sub></sup>, y<sub>i</sub> = g<sub>i</sub> on (Γ<sub>t</sub>)<sub>gi</sub>}
    * V<sub>y</sub> = {w| w(⋅) ∈ (H'(Ω<sub>t</sub>))<sup>n<sub>sd</sub></sup>, w<sub>i</sub> = 0 on (Γ<sub>t</sub>)<sub>gi</sub>}
    * for each i, (Γ<sub>t</sub>)<sub>gi</sub> and (Γ<sub>t</sub>)<sub>hi</sub> are complementary subsets of the domain boundary Γ<sub>t</sub>
    * g<sub>i</sub> is a given function

> finite element formulations:
  * fluid mechanics: ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρ (du/dt + u ⋅ ∇u - f) dΩ + ∫<sub>Ω<sub>t</sub></sub> ε(w): σ(u,p) dΩ - ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ + ∫<sub>Ω<sub>t</sub></sub> q∇ ⋅ u dΩ = 0
  * structural mechanics: ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρa dΩ + ∫<sub>Ω<sub>0</sub></sub> δE : S dΩ - ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρf dΩ - ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ = 0

###1.2.3 Conservation of Mass
* structural mass, m = ∫<sub>Ω<sub>t</sub></sub> ρ dΩ<sub>t</sub>
* assume structural mass is conserved at all times, therefore dm/dt = 0
* changing to reference configuration and taking time derivative inside:
  * dm/dt = d/dt ∫<sub>Ω<sub>t</sub></sub> ρ dΩ<sub>t</sub> = ∫<sub>Ω<sub>0</sub></sub> dρJ/dt  dΩ<sub>0</sub> = 0
  * can localize the results to any material point in the structure as dρJ/dt = 0
* at t = 0 the structure is undeformed, meaning J = 1
* obtain point-wise statement of conservation of mass: ρ<sub>0</sub> = ρ<sub>0</sub>(X) = ρJ
  * aka Lagrangian description of mass conservation

1.2.3 Conservation of Mass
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

###1.2.4 Structural Mechanics Formulation in the **Current** Configuration
* bring 1 term in reference configuration (∫<sub>Ω<sub>0</sub></sub> δE : S dΩ) into current configuration
  * δE = 1/2(F<sup>T</sup>∇<sub>x</sub>w + ∇<sub>x</sub>w<sup>T</sup>F), where ∇<sub>x</sub> = gradient with respect to spatial coordinates of the reference configuration
  * δE : S = ∇<sub>x</sub>w : P, where P = FS is the nonsymmetric 1st Piola-Kirchhoff stress tensor
* ∫<sub>Ω<sub>0</sub></sub> ∇<sub>x</sub>w : P dΩ = ... (p. 16) = ∫<sub>Ω<sub>t</sub></sub> ∇w : (J<sup>-1</sup>FSF<sup>T</sup>) dΩ where Cauchy stress tensor σ = J<sup>-1</sup>FSF<sup>T</sup>
  * the Cauchy stress, unlike the 2nd Piola-Kirchhoff stress, may be measured experimentally
  * due to symmetry of Cauchy stress tensor, ∫<sub>Ω<sub>t</sub> ∇w : σ dΩ = ∫<sub>Ω<sub>t</sub> ε(w) : σ dΩ where ε(w) = 1/2(∇w + ∇w<sup>T</sup>)
* structural mechanics in current configuration
  * Eq. 1.99 ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρa dΩ + ∫<sub>Ω<sub>t</sub></sub> ε(w) : σ dΩ - ∫<sub>Ω<sub>t</sub></sub> w ⋅ ρf dΩ - ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ h dΓ = 0
  * Eq. 1.100 ∫<sub>Ω<sub>t</sub></sub> w ⋅ (ρ(a-f) - ∇ ⋅ σ) dΩ + ∫<sub>(Γ<sub>t</sub>)<sub>h</sub></sub> w ⋅ (σn - h) dΓ = 0
  * because Eq. 1.100 holds for all w, ρ(a-f) - ∇ ⋅ σ = 0 at every point inside ∫<sub>Ω<sub>t</sub> and σn - h = 0 at every point inside the traction boundary (Γ<sub>t</sub>)<sub>h</sub></sub>
  1. ρ(a<sub>i</sub>-f<sub>i</sub>) - σ<sub>ij</sub>, i=0 in ∫<sub>Ω<sub>t</sub>,
  2. y<sub>i</sub> = g<sub>i</sub> on (Γ<sub>t</sub>)<sub>g<sub>i</sub></sub></sub>,
  3. σ<sub>ij</sub>n<sub>j</sub> = h<sub>i</sub> on (Γ<sub>t</sub>)<sub>h<sub>i</sub></sub></sub>
* boundary conditions for:
  1. displacement: y<sub>i</sub> = g<sub>i</sub> on (Γ<sub>t</sub>)<sub>g<sub>i</sub></sub></sub>
  2. velocity: u<sub>i</sub> = dg<sub>i</sub>/dt on (Γ<sub>t</sub>)<sub>g<sub>i</sub></sub></sub>
  3. acceleration: a<sub>i</sub> = d<sup>2</sup>g<sub>i</sub>/dt<sup>2</sup> on (Γ<sub>t</sub>)<sub>g<sub>i</sub></sub></sub>

###1.2.5 Structural Mechanics Formulation in the Reference Configuration
* ...

###1.2.6 Additional Boundary Conditions of Practical Interest
1. follower pressure load (p. 18-19)
2. elastic foundation (p. 19)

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

* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, ∀

###1.2.7 Some Constitutive Models
* ... p. 19-
* C(E) = ∂<sup>2</sup>φ(E)/∂E∂E where different forms of φ(E) lead to different constitutive relationships between stress and strain of material anisotropy (e.g. composite materials)
  * constitutive tensor C may be designed to represent various types of material anisotropy (e.g. composite materials)
  * simplest case is isotropic material C<sub>IJKL</sub> = (K - 2/3*μ)δ<sub>IJ</sub>δ<sub>KL</sub> + μ(δ<sub>IK</sub>δ<sub>JL</sub> + δ<sub>IL</sub>δ<sub>JK</sub>) where K and μ are the material bulk and Shear moduli related to the material Young's modulus, E, and Poisson's ratio, v

###1.2.8 Linearization of the Structural Mechanics Equations: Tangent Stiffness and Equations of Linear Elasticity
* linearization also gives rise to the equation of linear elastodynamics, which are often uses in structural modeling
* to arrive at this, we "perturb" the structure around its deformed state and **only keep** the terms that are **linear** in the displacement perturbation
  * δW(w,ybar) + (d/dε)δW(w,ybar + εy) |<sub>ε=0=0</sub> (Eq. 1.144)
  * where ybar structural displacement that defines its deformed state
  * where y small displacement perturbation
* ... p.22-
* virtual-work equations are linearized around the stress-free undisplaced configuration (ybar=0, Fbar = I, Ebar = 0, Sbar = 0)
  * linear elastodynamics Eq. 1.156 ∫<sub>Ω</sub> w ⋅ ρa + ∫<sub>Ω</sub> ε(w) : Cε(y) dΩ - ∫<sub>Ω</sub> w ⋅ ρf dΩ - ∫<sub>Γ<sub>h</sub></sub> w ⋅ h dΓ = 0
* equations of linear elastostatics are obtained by omitting the inertial term
  * Ω instead of Ω<sub>0</sub> or Ω<sub>t</sub> now because the reference and current configurations coincide

###1.2.9 Thin Structures: Shell, Membrane, and Cable Models (p. 25-)
* ...

##1.3 Governing Equations of Fluid Mechanics in Moving Domains
* the major difference of ALE from the Lagrangian approach, which is typically adapted for structural mechanics, is that the motion of the fluid mechanics problem reference domain does not follow the motion of the fluid itself
* ALE = arbitrary Lagrangian-Eulerian