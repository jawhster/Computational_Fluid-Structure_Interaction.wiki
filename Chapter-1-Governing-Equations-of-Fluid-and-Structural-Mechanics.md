* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ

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