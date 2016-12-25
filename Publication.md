* Why modified mass matrix physically works?
  * Use a Lagrangian approach, which is typically adopted for structural mechanics, because alternative ALE is used when the motion of the fluid mechanics problem reference domain does not follow the motion of the fluid itself. However, in our case, both the fluid and mechanics problem follow the same motion given a small impulse force for sound synthesis
  * 1.2.3 Conservation of Mass
    * Structural density ρ
    * To derive the dependence of the structural density on the structural displacement, we first define the structured mass m as m = ∫Ωt ρ dΩt (this allows us to add additional mass proportional to the density?)
    * Assume that the structural mass is conserved at all times dm/dt = 0 (this allows us to keep the same mass for the duration of the sound simulation?)
    * dm/dt = d/dt
