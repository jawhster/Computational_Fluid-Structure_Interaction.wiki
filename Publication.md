* ℝ4, α, θ, ⋅, ∈, Δ, ρ, φ, ψ, ⊂, ∂, ∇, λ, η, Σ, β, ∫, σ, Γ (gamma), γ (gamma), Ω, ⊗, τ, μ, ε, δ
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