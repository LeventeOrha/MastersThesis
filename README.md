# The effect of different numerical SPH models for giant-impact simulations

This repository contains the used codes and simulation results for my Master's thesis - "The effect of different numerical SPH models for giant-impact simulations"

Supervisor: Robert Wissing

Abstract:

Traditional Smoothed Particle Hydrodynamics (SPH) formulation tend to create artificial forces between materials, preventing proper mixing, which is a crucial part of Moon formation simulations. For Moon forming impacts, the composition of the impactor is not known, it could only be traced back from the resulting satellite, however, the Moon has almost the same isotopical composition as Earth - implying either equally compositioned impactor, or high mixing during the impact.
    
We test the different type of SPH formulations from the recent years (GDSPH and ISPH), as they had been shown to improve material mixing ([Wadsley et al., 2017](https://ui.adsabs.harvard.edu/abs/2017MNRAS.471.2357W/abstract)), to see if they make any difference in the results. We find that there is no clear better performance for either of the models, for a range of impact angles, and they do not show any convergence with increasing number of particles. We also implemented the Equation of State of [Wissing and Hobbs (2020a)](https://ui.adsabs.harvard.edu/abs/2020A%26A...635A..21W/abstract) into Gasoline 2, and we see that it is able to properly model material in a planetary impact scenario.