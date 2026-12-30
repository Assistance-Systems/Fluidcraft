<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# A wind with gusts in the lattice Boltzmann solver

A wind over land is never even. It swings by a tenth to a third of its speed, in gusts from a few metres to a few
hundred metres long, and they decide how far the wake behind a building reaches and how the wind feels round its
corners. The finite volumes have this turbulence in their turbulence model. The lattice Boltzmann solver follows the
large eddies in time, so they must come in with the wind.

With **gusts** on an inlet's wind profile, the wind comes into the tunnel with the swings and the stress that the land in
front of it gives it, and a rough ground holds it back as that land does. The two belong together: the friction of the
ground takes speed off the wind near it, and the gusts bring it down again from above. Without gusts the lattice solver
leaves out both, and the wind reaches the buildings as even as it came in.

## Set it up

In Studio: select the inlet, tick **Atmospheric wind profile** and then **Gusts come in with the wind**. The box is there
for a region that the lattice Boltzmann solver runs.

As a command:

```json
{"command": "boundary.wind", "region": "Tunnel", "name": "Inlet",
 "wind": {"reference_height": 10, "roughness_length": 0.03, "gusts": {}}}
```

and in the case file:

```toml
[setup.regions.boundaries.wind]
reference_height = 10.0
roughness_length = 0.03

[setup.regions.boundaries.wind.gusts]
```

| Setting | Empty gives | |
|---|---|---|
| `intensity` | 2.4 u*/U at the reference height: 17 % over grass, 32 % in a suburb | How much the wind swings along itself, as a share of its mean speed at the reference height |
| `length` | that of EN 1991-1-4, annex B | How long the gusts are along the wind, m |
| `seed` | 0 | Another number gives other gusts of the same kind |

The same seed gives the same gusts, on the processor and on the graphics card, and in a run that is taken up again.

The ground takes friction where it is a wall with a roughness length (*Roughness length z₀*). A smooth or a slip ground
takes none, as before.

## How many cells

An eddy near the ground is about as large as its height over it, so a grid carries the wind's own turbulence only from
a few cells up. Below that the wind is a few per cent off, more the lower.

* Take cells no larger than a third of the lowest height you ask about. With
  [finer cells round the part](lattice-refinement.md) they are there, and larger ones in the rest of the tunnel. The gusts
  go into the finer cells and out of them, and the ground holds the wind back by the height of the cells on it.
* Give the tunnel the width and the height the buildings need. Gusts longer than half the smaller of the two do not fit
  in it and are made shorter. The run says so.
* The longer the run, the surer the mean and the swings. All gusts pass a whole number of times over the last half of the
  run, which is what the means are taken over, so chance gives the wind at the inlet no other mean than that of the land.

A run in time over many cells is work for the graphics card.

## What comes in

The wind at a place is the mean of the land's log law and a sum of waves which that mean carries along at the speed U it
has at the reference height (Taylor's frozen turbulence; Kraichnan 1970). There are two kinds (Townsend 1976).

**Eddies of the ground** bring fast air down and slow air up, and hold the whole stress of the wind, −u′w′ = u*². At
the height z they are about 0.7 z long, with von Kármán's spectrum. Each is the curl of a potential that grows with the
height, so none goes through the ground and all are free of divergence:

    u′ = ∇ × (f(z) b sin θ),    θ = k · (x − U t) + φ

A linear map of place and velocity gives them their stresses (Smirnov, Shi & Celik 2001).

**Swirls** about the vertical are the large, slow swings of the wind and its direction. They reach down to the ground,
carry no stress, and have what the eddies leave of the variances. Together the standard deviations of the wind are 2.4,
1.9 and 1.25 times u* along it, across it, and up and down (Panofsky & Dutton 1984).

Among what makes the land rough, below some twenty roughness lengths, these would be more than the wind has: there it
swings by at most 0.6 of its mean speed, as over the tops of a wood (Katul et al. 1998), and the stress goes down with it.

The flow through the inlet is held at that of the mean, so the gusts put no pressure pulses on the tunnel.

## The friction of the ground

The ground is a mirror plane, and in the lowest cells the air feels a drag with the direction of the wind there:

    f = −C |u| u,    C = [T(z + Δ/2) − T(z − Δ/2)] u*² / (U² J Δ)

* U is the land's wind in the middle of the cell, at the height z, and Δ is the size of the cell.
* T is the share of the ground's friction that the air feels below a height: 0 at the ground and 1 from some way up. What
  makes the land rough takes it where it is, T = 1 − (1 − z/6z₀)² up to six roughness lengths, but no lower than the air
  can bring it down to. That is T = 1 − exp(−(z/1.15Δ)²) + 0.055 (ΔU/u*)²: the eddies that the cells hold, and the model
  of the smaller ones, which carries the more the faster one layer of cells is than the one below it. Over grass nine
  tenths of the drag are in the lowest cell and the rest in the second. Over a suburb with cells of 0.6 m it is spread over
  the lowest three metres, where the houses and trees that are not in the model would have been (Brown, Hobson & Wood 2001).
* J is the mean of |u| u over U² in a wind that swings as this one does: gusts rub harder than an even wind of the same
  mean. The swings count as no less than what a wind over land has by itself near the ground, 0.9 u* along it and 1.0 u*
  across it, since the lattice makes those where the gusts that came in do not reach down.

So the ground takes u*² off the wind when the wind has the mean of the land, more when it is faster and less when it is
slower, which holds the profile where it should be.

## How good it is

A wind of 8 m/s at 10 m over a flat land with nothing on it must stay as it came in. The table has its mean over the
land's, at the worst of six places from the inlet to 70 % of the tunnel's length:

| Land and cells | In the lowest cell | In the second | In the third | Above |
|---|---|---|---|---|
| z₀ = 0.3 m, cells of 5 m | +6 % at 2.5 m (−3 % with the cumulant collision) | −3 % | +3 % | within 3 % |
| z₀ = 0.5 m, cells of 2 m | ±5 % at 1 m | −5 % at 3 m | ±2 % at 5 m | within 4 % |
| z₀ = 0.5 m, cells of 0.6 m | −21 % at 0.3 m | −11 % at 0.9 m | −7 % at 1.5 m | within 6 % |

In the last row the two lowest cells are less than two roughness lengths up, inside the hedges and houses that make such
land rough, where no one can say what the wind is without having them in the model. Another set of gusts, with another
`seed`, moves the mean near the ground by up to some 5 %.

The swings stay near the land's all along the tunnel. Halfway, from the third cell to half the height, they are 1.5 to
2.3 u* along the wind, 1.3 to 1.7 across it and 0.8 to 1.5 up and down. See
[the validation case](../../validation/lbm-wind-over-land/README.md).

## What it leaves out

* **Balconies and ledges on the buildings.** Their walls are flat, and take the friction that the
  [law of the wall](lattice-wall-law.md) gives a smooth wall, or one as rough as you [say it is](wall-roughness.md).
* **Hills, heat and the turning of the wind with height.** The land is flat and even, and the air neither rises nor sinks
  by itself.
* **Other solvers.** The finite volumes take the gusts in their turbulence model and let the setting be. The case check
  says so.

## References

* A. R. Brown, J. M. Hobson & N. Wood (2001), Large-eddy simulation of neutral turbulent flow over rough sinusoidal
  ridges. *Boundary-Layer Meteorol.* 98, 411–441.
* EN 1991-1-4:2005, *Eurocode 1: Actions on structures. Wind actions*, annex B.
* T. von Kármán (1948), Progress in the statistical theory of turbulence. *Proc. Natl Acad. Sci.* 34, 530–539.
* J. C. Kaimal, J. C. Wyngaard, Y. Izumi & O. R. Coté (1972), Spectral characteristics of surface-layer turbulence.
  *Q. J. R. Meteorol. Soc.* 98, 563–589.
* G. G. Katul, C. D. Geron, C.-I. Hsieh, B. Vidakovic & A. B. Guenther (1998), Active turbulence and scalar transport
  near the forest–atmosphere interface. *J. Appl. Meteorol.* 37, 1533–1546.
* R. H. Kraichnan (1970), Diffusion by a random velocity field. *Phys. Fluids* 13, 22–31.
* H. A. Panofsky & J. A. Dutton (1984), *Atmospheric Turbulence*. Wiley.
* A. Smirnov, S. Shi & I. Celik (2001), Random flow generation technique for large eddy simulations and
  particle-dynamics modeling. *J. Fluids Eng.* 123, 359–371.
* A. A. Townsend (1976), *The Structure of Turbulent Shear Flow*, 2nd ed. Cambridge University Press.
