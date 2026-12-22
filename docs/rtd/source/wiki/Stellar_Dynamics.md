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

```{note}
PeTar also switches between algorithms based on two other parameters, `r_bin` and `r_in`. Those
parameters are however calculated directly from `r_out`.
```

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

```{note}
In most situations, lowering the value of `r_out` (and therefore using a shorter PeTar timestep)
will result in better performance for PeTar. If the gravity update takes longer than the hydro
in your runs, you may considerer lowering `r_out` mid-run to improve performance. Although `r_out`
should not be changed frequently, changing it once or a twice when gravity becomes prohibitively
expensive is appropriate -- this is a numerical choice that should not affect the accuracy of the
results if both `r_out` and `dt_soft` are changed together, as is the default in Torch.
```

The default values of `r_out` and `dt_soft` are shown in Figure {numref}`fig-petar-params`, along
with the relation between `dt_soft` and `r_out` for different switching criteria. The black lines 
denote the parameters caculated from the freefall-based switching criterion, for which it is 
recommended to use $n_s \geq 64$. The grey lines are calculated from the velocity dispersion-based 
switching criterion, which is the one used in PeTar when the parameters are not set manually. 
[Wang et al. 2026][4] demonstrate that choosing parameters from the freefall-based switching 
criterion is more accurate for systems with substructure or high binary fractions. 

```{figure} ./images/petar_dtsoft_rout.png
:name: fig-petar-params
:width: 50%
:align: center
Recommended `dt_soft` as a function of `r_out` for different switching criteria. The Torch default
is shown as the magenta star. Changing `r_out` will change `dt_soft` by moving it along a line
parallel to the black lines shown in the plot. 
```

[4]: https://scixplorer.org/abs/2026ApJ...998..233W/abstract

### Torch timesteps
The global Torch timestep is set by a combination of the PeTar and FLASH timesteps. The PeTar 
timestep must be a positive power of 2 of `dt_soft`. As the default `dt_soft`
is 1 year, this means that the PeTar timestep can be $2^n$ years, where $n \geq 0$. The Torch
timestep is therefore set to the maximum PeTar timestep allowed for the FLASH timestep. For
example, for a FLASH timestep of 21.5 years, for the default `dt_soft`, the corresponding PeTar
timestep would be 16 years; the global Torch timestep would then also be set to 16 years.
Torch timesteps for the default `dt_soft` are shown in Figure {numref}`fig-petar-dt`. 

```{figure} ./images/petar_dttorch_dtflash.png
:name: fig-petar-dt
:width: 50%
:align: center
Global Torch simulation timestep as a function of FLASH timestep, for the ph4 and PeTar N-body
solvers.
```
<!---
## PeTar algorithms

### Slow-down algorithmic regularization

### Hermite integrator

### Changeover region

### P^3T method
-->
