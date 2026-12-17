# Turbulent pipe flow of a shear-thinning fluid: friction factor (Dodge and Metzner) (`turbulent-pipe-shear-thinning-dodge-metzner`)

Status: **not-validated skeleton.** The pipe below is not built yet; the quick run exercises the
turbulence model's per-cell viscosity of a power-law fluid on a plane channel and checks that the
friction moves towards the correlation.

## Purpose
Checks that the turbulence models see the viscosity the non-Newtonian law gives at each cell and
at the wall, against the friction factors measured by Dodge and Metzner. Model page:
docs/models/turbulence-local-viscosity.md.

## Reference
D. W. Dodge, A. B. Metzner, "Turbulent flow of non-Newtonian systems", AIChE Journal 5(2),
189-204, 1959, doi:10.1002/aic.690050214.

## What to compare
The Fanning friction factor f against the Metzner-Reed Reynolds number Re_MR = rho V^(2-n) D^n /
(K 8^(n-1) ((3n+1)/(4n))^n) for power-law fluids of flow index n = 0.36, 0.52, 0.73 and 1.0
(the paper's experimental fluids), in the turbulent range 3e3 to 3.5e4. The paper's correlation
is 1/sqrt(f) = (4/n^0.75) log10(Re_MR f^(1-n/2)) - 0.4/n^1.2; it is in the quick run's test (to
be checked against the paper before the case is called validated), and the digitised
measurements are the numbers to compare with.

## Set-up
A smooth pipe (axisymmetric wedge) or a long plane channel at the pipe's hydraulic diameter,
fully developed; power-law fluid with the consistency set from Re_MR; SST with low-y+ walls (the
viscosity at the wall is far below the law's value at 1/s, which a wall function on a power-law
fluid does not see); the friction factor from the wall shear stress or the pressure gradient.

## Reference data
reference.csv holds no values yet: Dodge and Metzner's friction factors are still to be
digitised from the paper's figures (and their uncertainty), before the case can be called
anything but not-validated.
