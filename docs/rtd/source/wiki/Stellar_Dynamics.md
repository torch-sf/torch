# Stellar dynamics

Torch includes a treatment of collisional stellar dynamics. The default stellar dynamics code
used in Torch is [PeTar][1]. PeTar is a hydrid code which relies on three different codes to
handle stellar dynamics at different seprations. To resolve binaries and higher-order multiples,
it uses the slow-down algorithmic regularization code [SDAR][2]. Short-range interactions are
calculated with a Hermite integrator, also implemented within SDAR. Long-range interactions are
calculated with a Barnes-Hut tree implemented via [FDPS][3]. The star-to-star distance at which
PeTar switches between algorithms is set based on the `r_out` parameter, which is itself set by
the user. To accurately integrate the stars' orbits, the PeTar timestep `dt_soft` must be set
in conjunction with `r_out`. The sections below describe the default set of PeTar parameters in
Torch, followed by more details on the different stellar dynamics regimes within the code.

[1]: https://scixplorer.org/abs/2020MNRAS.497..536W/abstract
[2]: https://scixplorer.org/abs/2020ascl.soft02001W/abstract
[3]: https://scixplorer.org/abs/2016PASJ...68...54I/abstract

## PeTar usage in Torch

### Default PeTar parameters
By default, the changeover radius `r_out` is set to
```
p['r_out'] = 0.001 | units.pc
```
in Torch. This value can be scaled up or down by the user in `torch_user.py`. The corresponding
timestep `dt_soft` is set automatically in `torch_mainloop.py` via the `set_petar_parameters`
function. It's default value is 1 year, and it is scaled up or down with `r_out` based on
```
dt = (r_out**3 / (1e-3 | units.pc)**3)**(1./2) * (1.0 | units.yr)
```
The exponent on `r_out` comes from the freefall-based switching criterion presented in 
[Wang et al. 2026][4]. `set_petar_parameters` also sets the radius for slow-down algorithmic
regularization, `r_bin`, from
```
r_bin = r_out / 12.5
```
The factor of 12.5 between `r_bin` and `r_out` is the default PeTar ratio. 

[4]: https://scixplorer.org/abs/2026ApJ...998..233W/abstract

### Torch timesteps

## PeTar algorithms

### Slow-down algorithmic regularization

### Hermite integrator

### Changeover region

### P^3T method
