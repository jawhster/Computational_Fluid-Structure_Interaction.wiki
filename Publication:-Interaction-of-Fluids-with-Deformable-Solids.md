* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ, Φ

[http://matthias-mueller-fischer.ch/publications/casa2004.pdf](http://matthias-mueller-fischer.ch/publications/casa2004.pdf)

* in this paper, model the exchange of momentum between Lagrangian particle-based fluid models and solids represented by polygonal meshes
  * to model the solid-fluid interaction, we use virtual boundary particles
  * they are placed on the surface of the solid objects according to Gaussian quadrature rules allowing the computation of smooth interaction potentials that yield stable simulations
* keywords: SPH = smoothed particle hydrodynamics
* interactions between **particle based fluids ( -> SPH - > Lagrangian particles)** and **mesh based deformable solids ( -> FEM -> polygonal mesh)**
* Desbrun and Cani [9] were among the first to use SPH [10] to derive interaction forces for particle systems
* in [13], Muller et. al derived inter particle forces from SPH and the Navier Stokes equation to simulate water with free surfaces at interactive rates
* key contribution of this paper is to place these ghost (or special boundary) particles onto boundary triangles of deformable objects and to derive their locations and weights according to **Gauss integration** [17], which allows us to model fluid-solid interactions stably at interactive rates
* quantities such as density ρ, viscosity μ, deformation u, or velocity v are all mathematically expressed by continuous functions over space and time
* solid
  * ρ(∂<sup>2</sup>/∂t<sup>2</sup>)u = ∇ ⋅ σ<sub>s</sub>(u) + f
    * Newton's equation of motion, namely that the change of momentum on the left hand side is equal to the internal elastic forces due to the stresses σ<sub>s</sub> plus externally applied body forces f
    * stresses σ<sub>s</sub> are functions of the displacements u
* incompressible Newtonian fluids
  * ρ(∂v/∂t + v ⋅ ∇v) = ∇ ⋅ σ<sub>f</sub>(v) + f
    * where σ<sub>f</sub> = 2με(v) - pI is viscosity stress and pressure stress
      * where μ = viscosity
      * where ε = strain rate tensor
      * where p = scalar pressure
    * we use particle based methods so this term v ⋅ ∇v can be omitted
  * ∇ ⋅ v = 0
    * velocity field is divergence free

###3.1 Boundary Conditions
* Γ = geometrical domain of the interface Γ defined as surface between the volumetric solid continuum and the volumetric fluid continuum

###3.2 No-Penetration Condition
* if solid is impermeable, no fluid element is allowed to cross the boundary
* (∂u/∂t - v) ⋅ n = 0 at the boundary Γ
  * components of velocity of fluid and velocity of solid that are perpendicular to Γ are equal

###3.3 No-Slip Condition
* (∂u/∂t - v) x n = 0 at the boundary Γ
  * velocity components tangential have to be equal
* if both independent boundary conditions hold, we have ∂u/∂t = v; i.e. both materials have the same velocity at the boundary

###3.4 Actio = Reactio
* Newton's 3rd Law demands the **continuity of stresses σ<sub>s</sub> and σ<sub>f</sub>** throughout the boundary
  * i.e. traction forces of the solid g<sub>s</sub>
  * i.e. traction forces of the fluid g<sub>f</sub>
  * g<sub>s</sub> = σ<sub>s</sub>n = σ<sub>f</sub>(-n) = -g<sub>f</sub>
    * n = solid outward normal
    * -n = fluid outward normal

##4 Computational Model
1. solid object is represented by a mesh and
2. the displacements, velocities, and forces are carried by the nodes of the mesh
* for fluid in this paper, we focus on Lagrangian methods
  1. fluid is represented by a set of particles
  2. positions, velocities, and internal forces are carried by the particles
* interaction between particles and triangulated surfaces
* figure 3d: convolution yields bulge-free smooth isosurfaces

###4.1 Interaction of Particles with Triangles
* distance of a point p from a triangle t as d(p,t) = min<sub>x∈t</sub> |p-x|
* distance of a point from a triangulated surface T as d(p,T) = min<sub>t∈T</sub> d(p,t)
* discontinuous first derivatives of the distance field lead to discontinuous derivatives in forces since the **forces depend** on the distance field
* define potential Φ of a point p with respect to a triangulated surface T which is not a Eucledian distance anymore
  * Φ(p,T) = Σ<sub>t∈T</sub> d(p,t)W(d(p,t),h) which is C<sup>0</sup> and C<sup>1</sup> continuous everywhere
  * still issues with this because generates distorting

###4.2 Convolution Surfaces
* bulge-free surface around a skeleton S, is to define a scalar function F<sub>s</sub> as the convolution F<sub>s</sub>(p) = ∫<sub>x∈s</sub> W(p-x) dx
  * in this case, all triangles contribute as a whole to the sum and generate bulges

###4.3 Gaussian Boundary Particles
* to solve the convolution integral, we use Gauss quadrature rules
* for the interaction potential of a particle p due to triangle t by the convolution
  * f<sup>ra</sup>(p,t) = ∫<sub>x∈t</sub> τ<sup>ra</sup>(|p-x|) dx
* for the interaction potential of a particle p with a single triangle t, we get
  * U(p,t) = ∫<sub>x∈t</sub> U(p-x) dx
  * U(p,t) ~ A Σ<sub>i</sub> w<sub>i</sub>U(p-x<sub>i</sub>)
    * where A is the surface area of t
    * x<sub>i</sub> the sampling points
    * w<sub>i</sub> weights according to a chosen quadrature rule
* use 7 point rule which has convergence order O(L<sup>6</sup>) with respect to triangle size L
  * these sampling points can be interpreted as boundary particles
  * placed and weighted according to the chosen Gauss quadrature rule
* we propose a Lennard-Jones-like force that models both repulsion and adhesion to the contact surface
* we define the force acting on particle p due to triangle t by the convolution
  * f<sup>ra</sup>(p,t) = ∫<sub>x∈t</sub> τ<sup>ra</sup>(|p-x|) dx
* force acting on particle p due to triangle t by the convolution
  * f<sup>ra</sup>(p,t) = ∫<sub>x∈t</sub> τ<sup>ra</sup>(|p-x|) dx
    * where τ<sup>ra</sup> is **dependent** on the **distance** of the surface element from the particle p and has unit force per area in order to yield a force when integrated over the triangle
* to model repulsion and adhesion
  * τ<sup>ra</sup>(r) = if r < h, k * ((h-4)<sup>4</sup> - (h-r<sub>0</sub>)<sup>2</sup>(h-r)<sup>2</sup>)/(h<sup>2</sup>r<sub>0</sub>(2h-r<sub>0</sub>)); otherwise, = 0
  * where h = interaction range
  * where k = stiffness
  * order 4 repulsion term
  * order 2 attraction term
* designed to be zero for r = r<sub>0</sub> which is the **preferred distance** of fluid particles from the interface
* for r = 0, the traction is finite (τ<sup>ra</sup>(0) = k)
* for r = h, the traction and 1st derivative vanish (important for robust real-time simulation)

* TBC