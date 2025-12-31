## PRELIMPFlow - Particle Resolved Eulerian-Lagrangian Interaction Module for Particulate Flows

## Version
Current stable release: **v1.0.0**  
DOI: https://doi.org/10.5281/zenodo.18107586

### Installation
PRELIMPFlow needs a stable and working [**IBAMR** ](https://ibamr.github.io/)installation. IBAMR can be easily installed using the latest [*autoibamr*](https://github.com/IBAMR/autoibamr) tool. PRELIMPFlow is built over the **ConstraintIB** module of IBAMR. If you can run any 3d examples (e.g. falling_sphere) of ConstraintIB, you are good to go with PRELIMPFlow.

![Structure of PRELIMPFlow](docs/flowchart.jpg)

### Some terminologies
1. **Particles** - Rigid, spherical, inertial structures with all 6 degrees of freedom unconstrained. You can give size and material properties of these particles in the input3d file. Software generates Lagrangian markers for these particles. These particles are tagged with integer '0'
2. **Static structures** - Any structure other than `Particles' that is inside the domain. Lagrangian markers of these structures are to be given in blocks.vertex.
3. **Walls** - All straight walls (both domain walls and static structure walls). PRELIMPFlow currently supports only planar walls (4 corners of the plane is required).
4. **Wall particles** - If a wall is not planar, walls can be populated with stationary, rigid, spherical, particles called as 'wall particles'. Wall particles do not interact with each other and they do not disturb fluid flow. Wall particles are tagged with integer '1'. In this document, unless mentioned as "wall particle", the word "particle" refers to those in point 1.
5. **batch** - in the case of particles incoming through an inlet, 'batch' signifies number of particles to be activated at a time. If all the particles are already inside the domain (examples/hopper), batch = number of particles.
6. **dry and wet simulations** - a "dry" simulation is where there is no fluid and hence only DEM is run. A "wet" simulation is where particles and fluid interact. A "dry" simulation ignores all fluid properties, initial and boundary conditions.


### Assumptions
1. Particles, Walls, Wall particles, Static structures bear same material properties.

### Things to be taken care before running a simulation
* All the particles and static structures are inside the domain.

### Setup a simulation (Pre-processing)
* The software needs an input file **input3d** which has informations about geometry, mesh, solvers to be used, number of structures (particles + static strucutures), material properties of structures, file printing etc. Remember, number of structures = number of particles + number of static structures.
* All the particles' initial position, radius and tag are to be given in **comFile.dat**. If present, all the wall particles' position, radius and tag are to be given in **wallParticleInfo.dat**. 
* Static structures are filled with Lagrangian markers whose positions are to be given in **blocks.vertex**. First line of blocks.vertex signifies the total number of markers in that file.
* File path for comFile.dat, wallParticleInfo.dat, blocks.vertex are to be mentioned in input3d. 

### Running
PRELIMPFlow can be compiled using a Makefile or cmake similar to IBAMR (see https://ibamr.github.io/linking). For example, 
* **Makefile**
   - make -j
* **cmake**
   - mkdir build
   - cd build
   - cmake ..
* **Execution**
   - ./main3d path/to/input3d or ./build/main3d path/to/input3d (if running from the start)
   - ./main3d path/to/input3d restart_IB2d file_number (if restarting from a file 'restart_IB2d/file_number')

### Post-processing
* All the particles data over time (positions, translational and rotational velocities) are printed into ParticlesDump/Particles_states. This data can be converted into desired formats like vtk before visualization. An example has been given in examples/AiRollingTests/Flat/extract.C
* Flow fields and static structures can be visualized in the typical IBAMR way using files in the viz_FS folder.

### examples
Few standard examples on *dry* and *wet* simulations have been given in the *examples* folder. Below are the references to these examples.
1. AiRollingTests (Flat/Slope) - A disk is made to roll on a flat (or sloped) surface. Under the action of rolling friction, the disk slows down and eventually stops rolling. Refer https://www.sciencedirect.com/science/article/pii/S0032591010005164
2. DKT - Two spheres falling in a quiscent, viscous fluid exhibiting the phenomenon of drafting, kissing and tumbling. Refer https://www.sciencedirect.com/science/article/pii/S0021999100965422
3. hopper - 294 spherical particles falling through a hopper. Refer https://link.springer.com/book/10.1007/3-540-27720-X

### Cite

### Contact for querries and collaboration
- nayaksagar226@gmail.com
- www.linkedin.com/in/sagar-nayak-570aab193

### Acknowledgement
* Dr. Prapanch Nair, Dr. Zhenjiang You, Dr. Yuchen Dai, Prof. Geoff Wang, Prof. Boyce Griffith, Dr. Amneet Bhalla
