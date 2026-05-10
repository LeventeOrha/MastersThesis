# The effect of different numerical SPH models for giant-impact simulations

This repository contains the used codes and simulation results for my Master's thesis - "The effect of different numerical SPH models for giant-impact simulations"

**Supervisor:** Robert Wissing

## Abstract:

Traditional Smoothed Particle Hydrodynamics (SPH) formulation tend to create artificial forces between materials, preventing proper mixing, which is a crucial part of Moon formation simulations. For Moon forming impacts, the composition of the impactor is not known, it could only be traced back from the resulting satellite, however, the Moon has almost the same isotopical composition as Earth - implying either equally compositioned impactor, or high mixing during the impact.
    
We test the different type of SPH formulations from the recent years (GDSPH and ISPH), as they had been shown to improve material mixing ([Wadsley et al., 2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.471.2357W/abstract)), to see if they make any difference in the results. We find that there is no clear better performance for either of the models, for a range of impact angles, and they do not show any convergence with increasing number of particles. We also implemented the Equation of State of [Wissing and Hobbs (2020a)](https://ui.adsabs.harvard.edu/abs/2020A%26A...635A..21W/abstract) into Gasoline 2, and we see that it is able to properly model material in a planetary impact scenario.

## File system:

- datafiles: source datafiles, both planets ($\rho(r)$ distribution), material file and impact parameters
- EOS: Varpoly Equation of State, with a test case
- Figures: All figures created (png + pdf)
- Relax: Relaxed SPH planetary files, in the form `<planet name>_<exponent of resolution>.00215(.Material[1-5])`, with their material data
  - datafiles: Initial SPH files, before relaxation, relaxation parameters
  - Lattice_input: Test case files, non-relaxed planets (1 step done only)
  - Stability_test: One relaxed planet, 215 steps with GDSPH and then 215 steps with TSPH
- Results: Simulation results, each folder named in the same way as in `Results.md`
  - Each folder contains the last timestep (with material data), the log file and an animation
- Analyse.py: Analyse an arbitrary simulation output file. Run with: `python Analyse.py <simulation filename to use, WITHOUT material part>`
- Animation.py: Animate an arbitrary simulation. Change impact name and results directory in code if needed.
- build_planets.py: Build up planets and place them, setting up the whole impact
- Figures.py: Creating separate figures. Uncomment the needed function in the end and run.
- Impact_4mat.dat_material: Impactor material data
- Planet.py: Build up an SPH planet based on a $\rho(r)$ disrtibution file
- readtipsy.py: Read Gasoline output binary files
- Relax_2mat.dat_material: Material data for relaxation
- Results.md: Table containing the main simualation results (same as Table 4.2 in thesis), plus velocities needed for specific impact angles so $L_{imp}=1.26$
- Run_gasoline.py: Wrapper program, simply running it will perform:
  - Planetary builds from $\rho(r)$ disrtibution
  - Relaxing the planets
  - Setting up the impact
  - Simulating the impact with Gasoline2
  - Analyzing the impact results
  - Animating the whole impact

## Useage

Before running a simulation, make sure to change the following variables:
- Planet.py: `gasoline` - str, path to gasoline executable
- build_planets.py: 
  - `target_file` - str, $\rho(r)$ disrtibution file of target
  - `target_name` - str, name of target
  - `impactor_file` - str, $\rho(r)$ disrtibution file of impactor
  - `impactor_name` - str, name of impactor
  - `r` - float, initial distance between the planets
  - `phi` - float, impact angle in degrees
- Run_gasoline.py:
  - `N_tot` - float, total number of particles to use
  - `n_steps` - int, number of steps to take
  - `notify` - bool, whether to send an email when the code is done - change target email in line 152.
  - `gasoline` - str, path to gasoline executable
    - Gasoline executables should be named `gasoline_<Character to represent the model, [T, GD, IT, IGD]>`

Run the whole simulation and analyse the results with:

`python Run_gasoline.py <Impact name> <Character to represent the model, [T, GD, IT, IGD]> <Impact velocity (km/s)>`