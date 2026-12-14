# Glass-bead slurry in a horizontal pipe (Kaushal et al. 2005) (`fv-mixture-slurry-pipe`)

## Purpose
Validation of the mixture (drift-flux) model for settling solids in turbulent pipe flow: in a
horizontal slurry pipe the beads settle towards the bottom and the turbulence lifts them; the
vertical profile of the volume fraction is the balance of the two, and the pressure drop
follows from the mixture's density and viscosity. The case checks the slip of settling
particles, hindered settling, the turbulent dispersion of the fraction (ν_t/Sc_t) and the
mixture viscosity at high concentration. Dredging pipelines, mine tailings and hydraulic
transport are designed with these profiles.

## Reference
Experiment: Kaushal, D. R., Sato, K., Toyota, T., Funatsu, K. & Tomita, Y. (2005), Effect of
particle size distribution on pressure drop and concentration profile in pipeline flow of
highly concentrated slurry, *Int. J. Multiphase Flow* 31, 809–823. Glass beads with a mean
diameter of 440 µm (geometric standard deviation 1.2), of 125 µm (1.15) and an equal-mass
mixture of the two, in a horizontal pipe of 54.9 mm diameter, at mean velocities up to 5 m/s
and overall volume fractions up to 50 %; pressure drop, and concentration profiles from
isokinetic sampling probes traversed in the horizontal, 45° inclined and vertical planes through
the axis (abstract). The 440 µm beads change their profile markedly as a sliding bed forms.

reference.csv holds no numbers yet: the vertical profiles and pressure drops of the single-size
runs are to be digitised from the paper's figures (with the figure numbers); the bead density is
to be taken from the paper.

Candidate search (secondary settling tanks and slurry pipes): no open data set with measured
concentration profiles was found. The 4TU.ResearchData set of de Hoog (2024), Data accompanying
PhD thesis Transient Hydraulic Transport in Pipelines, doi:10.4121/ea20cfbe-8ae5-41ff-80fc-955793342a9f,
is open but holds time traces of density waves and of the erosion of sand beds in pipes
(electrical resistivity tomography), a transient case for later. Secondary settling tanks have
no open data set we could find; this case is the sediment counterpart of the bubble cases until
one is found.

## Set-up
From the paper (to be completed from the full text before the first full run):
* Pipe: horizontal, 54.9 mm diameter; a developed-flow length of at least 50 diameters, or a
  periodic pipe driven by the measured flow rate.
* Solids: glass beads of one size per run (440 µm or 125 µm; the equal-mass mixture needs two
  dispersed phases, which the model does not have); density from the paper.
* Flow: the mean velocity and overall volume fraction of each run (up to 5 m/s and 50 %).
* Model: mixture model, dispersed particles, Schiller–Naumann drag, hindered settling (automatic
  Richardson–Zaki exponent), mixture viscosity on, packing limit 0.6 for beads, steady RANS
  (k-ε or SST), turbulent Schmidt number 1 (to be varied), gravity across the pipe.
* Mesh: at least 30 cells across the diameter, refined at the wall (wall functions).
* Measured: volume fraction against height on the vertical diameter (and the 45° and horizontal
  planes), pressure drop per metre.

## Results
None yet. The quick run is a small steady 2D channel (`steady_channel_with_sand_stays_bounded`):
an inlet brings 1 % sand of 0.1 mm into a 0.4 m × 0.06 m channel at 0.05 m/s; the run stays
between 0 and the packing limit and the sand gathers towards the floor. It does not compare with
the experiment.

## Tolerances
None yet (status not-validated). Target: the volume fraction at the pipe's centre and the shape
of the vertical profile for the 125 µm beads; the 440 µm runs with a sliding bed reported only.

## Known limitations
* No granular stresses: a sliding or stationary bed is held at the packing limit, without bed
  friction or yield stress, so the 440 µm runs at low velocity are out of reach.
* One dispersed phase and one diameter: the mixture of two sizes cannot be modelled.
* No wall or lift forces on the particles; turbulent dispersion is the ν_t/Sc_t diffusion of the
  fraction only, so the profile depends on Sc_t.

## How to run
`cargo xtask validate fv-mixture-slurry-pipe` (quick tier: the smoke test, seconds). The full
runs do not exist yet (3D steady RANS, minutes to an hour each).

## Sources (clean-room)
* Kaushal, Sato, Toyota, Funatsu & Tomita (2005), Int. J. Multiphase Flow 31, 809–823 (the
  experiment; abstract read for the set-up).
* de Hoog (2024), Data accompanying PhD thesis Transient Hydraulic Transport in Pipelines,
  4TU.ResearchData, doi:10.4121/ea20cfbe-8ae5-41ff-80fc-955793342a9f (open data, transient).
* Richardson & Zaki (1954), Trans. Instn Chem. Engrs 32, 35–53 (hindered settling).
* Krieger & Dougherty (1959), Trans. Soc. Rheol. 3, 137–152 (mixture viscosity).
* Manninen, Taivassalo & Kallio (1996), VTT Publications 288 (the mixture model).
