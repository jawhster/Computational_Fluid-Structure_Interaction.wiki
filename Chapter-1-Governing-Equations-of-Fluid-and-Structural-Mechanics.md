* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε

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