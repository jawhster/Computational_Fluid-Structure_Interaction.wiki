[http://matthias-mueller-fischer.ch/publications/casa2004.pdf](http://matthias-mueller-fischer.ch/publications/casa2004.pdf)

* in this paper, model the exchange of momentum between Lagrangian particle-based fluid models and solids represented by polygonal meshes
  * to model the solid-fluid interaction, we use virtual boundary particles
  * they are placed on the surface of the solid objects according to Gaussian quadrature rules allowing the computation of smooth interaction potentials that yield stable simulations
* keywords: SPH = smoothed particle hydrodynamics
* interactions between **particle based fluids ( -> SPH - > Lagrangian particles)** and **mesh based deformable solids ( -> FEM -> polygonal mesh)**
* Desbrun and Cani [9] were among the first to use SPH [10] to derive interaction forces for particle systems
* in [13], Muller et. al derived inter particle forces from SPH and the Navier Stokes equation to simulate water with free surfaces at interactive rates
* key contribution of this paper is to place these ghost (or special boundary) particles onto boundary triangles of deformable objects and to derive their locations and weights according to **Gauss integration** [17], which allows us to model fluid-solid interactions stably at interactive rates
* quantities such as density