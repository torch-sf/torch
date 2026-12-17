# Radiation

Torch includes a treatment of radiation from individual massive stars. There are two radiation
solvers, a ray-tracing scheme [Fervent][2] and Variable Eddington Tensor closure scheme
[VETTAM][1] (default). Both use two radiation bands (far-ultraviolet and ionizing
radiation). How the number of photons and their average energy are calculated for each
band is described [here](Stellar_Feedback_Stellar_atmospheres).

```{note}
Although VETTAM is now the default radiation solver as of `torch-v2.3`, it has not yet been used
in published work. Please note that all Torch papers published until the end of 2026 used the
radiation solver [Fervent][2]. Both methods are supported, and VETTAM is suggested as
default because it can significantly speed up simulations with a large number of massive stars.
```
[1]: https://scixplorer.org/abs/2022MNRAS.512..401M/abstract
[2]: https://scixplorer.org/abs/2015MNRAS.454..380B/abstract

## VETTAM
VETTAM uses a variable Eddington tensor method to calculate the radiation field at each location
on the FLASH grid with a 2nd-moment closure. It is generally faster than more accurate
ray-tracing methods (e.g., Fervent) while being more accurate than methods relying on the
1st-moment closure. The performance of VETTAM is significantly less sensitive to number of
sources compared to ray-tracing methods; however, its performance depends on the number of 
gas cells.

### Running VETTAM

The default parameters for VETTAM can be found in ```flash.par.turbsph_standard```.
The files ```opacity.inp```, ```kP_h2001.dat```, and ```kR_h2001.dat``` needs to be linked
to your run directory for VETTAM to work (this is handled automatically is using the provided
run.sh). Below is a table of the relevant vettam parameters that are useful to know and modify
to suite different simulations, including notes about their uses.

| Parameter        | Notes              |
| -------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `rt_rtol`                                                                              | Tolerance of implicit radiation update solve. The maximum value to set this if petsc isn't converging is 1e-2.                                                                                                                                                                                                                                                                    |
| `rt_maxits`                                                                            | Maximum iterations before attempting subcycling. This can also be raised to help with convergence, but less helpful than raising the tolerance.                                                                                                                                                                                                                                   |
| `rt_healpix_nSide`                                                                     | This sets the number of healpix tessellations for raytracing from each cell. Must be multiple of 2. 2 is recommended; higher values are more accurate but much slower and memory intensive.                                                                                                                                                                                       |
| `rt_nrOfAngleGroups`                                                                   | This controls how many angle groups are used for the raytracing step. If you have many blocks and VETTAM runs out of memory, this splits the raytrace steps into multiple, dividing the raytracing step over the specified number of angle groups. raytrace*.log file will inform the memory consumption of raytracing per cpu and will help in setting this parameter correctly. |
| `sigma_star`                                                                           | This is the Gaussian source size in units of dx for radiation injection from each star. Keeping this at 0.1 ensures that VETTAM still treats the stars as point sources of radiation.                                                                                                                                                                                             |
| `noSink_VETTAM`                                                                        | This flag sets whether to use VETTAM if there are no sinks. This should be kept as true, because you can have stars with no sinks.                                                                                                                                                                                                                                                |
| `noStar_VETTAM`                                                                        | This flag sets whether to use VETTAM if there are no stars. This can be set to false, since we can skip the expensive raytracing step if there are no sources on the grid.                                                                                                                                                                                                        |
| `rt_etens`                                                                             | This sets the closure method for VETTAM. For production runs, this should always be "vet".                                                                                                                                                                                                                                                                                        |
| `rt_linearsolver`                                                                      | This sets the linear solver for the PETSC solve step. This can be changed if there are convergence issues, but I've found this rarely helps.                                                                                                                                                                                                                                      |
| `preconditioner`                                                                       | This sets the preconditioner for the PETSC solve step. This can be changed if there are convergence issues, but I've found this rarely helps.                                                                                                                                                                                                                                     |
| `rt_freqbands = 2`<br>`rt_band1 = "EUV"`<br>`rt_band2 = "FUV"`                         | This sets the number and type of frequency bands to solve.                                                                                                                                                                                                                                                                                                                        |
| `dust_euvopac_value`                                                                   | This sets the opacity of dust to EUV photons.                                                                                                                                                                                                                                                                                                                                     |
| `dust_fuvopac_value`                                                                   | This sets the opacity of dust to FUV photons.                                                                                                                                                                                                                                                                                                                                     |
| `dusttoGasRatio`                                                                       | This sets the dust to gas ratio is units of the solar value.                                                                                                                                                                                                                                                                                                                      |
| `ion_sigmaH`                                                                           | This sets the cross section of H atoms to EUV Photons.                                                                                                                                                                                                                                                                                                                            |
| `xl_rad_bc`<br>`xr_rad_bc`<br>`yl_rad_bc`<br>`yr_rad_bc`<br>`zl_rad_bc`<br>`zr_rad_bc` | This sets the radiation boundary conditions. The default value of 6 is Marshak boundary conditions. This must stay at 6 to prevent convergence issues in the FUV band.                                                                                                                                                                                                            |

### How is radiation treated in each band?

VETTAM's FUV and Lyman-continuum bands handles radiation in the 5.6$--$13.6 eV
and > 13.6 eV ranges. VETTAM uses one cross-section per band and per physical process.
In practice, it means that VETTAM uses a fixed dust opacity for each band, and a fixed
cross-section for ionization in the Lyman continuum band. Each source emits its radiation
in each band at one specific photon energy. The source to photon properties mapping is described
in the [stellar feedback](Stellar_Feedback_Stellar_atmospheres) section of the documentation.

```{note}
The default cross-sections for dust and neutral hydrogen that are provided in
`flash.par.turbsph_standard` are derived from the spectrum of a fully sampled stellar
population in Starburst99. They should be updated if running with a different
initial mass function or an otherwise different stellar population.
```

## Fervent

Fervent is a ray-tracing algorithm which casts rays from each source at each timestep.
Its performance scales with the number of sources and can become prohibitively slow for
simulations with many stars. The default parameters for Fervent can be found in ```flash.par.fervent```.

```{warning}
The walltime per timestep increases very strongly with the number of sources, and can vary
a lot timestep-to-timestep. Simulations with a large number of sources have sometimes spent
several hours in a radiation step. For new Torch runs, we recommend using VETTAM, unless the
run has large numbers of cells (due to e.g., a high maximum refinement level)
but a low number of radiation sources.
```

### How is radiation treated in each band?
Fervent uses one dust cross-section for both bands used in Torch. For ionization, it uses
an energy dependent cross-section. The source to photon properties mapping is described
in the [stellar feedback](Stellar_Feedback_Stellar_atmospheres) section of the documentation.
