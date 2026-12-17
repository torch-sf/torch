# Radiation

Torch includes a treatment of radiation from individual massive stars. The default radiation
solver used in Torch is [VETTAM][1]. Two radiation bands (for far-ultraviolet and ionizing
radiation) are implemented in Torch. A discussion of how the number of photons and their average
energy are calculated for each band can be found [here](Stellar_Feedback_Stellar_atmospheres).

```{note}
Although VETTAM is now the default radiation solver as of `torch-v2.3`, it has not yet been used
in published work. Please note that all Torch papers published until the end of 2026 used the
radiation solver [Fervent][2]. Although we recommend that all new simulations use VETTAM, we also
provide below information relevant for post-processing simulations that were run with Fervent.
```
[1]: https://scixplorer.org/abs/2022MNRAS.512..401M/abstract
[2]: https://scixplorer.org/abs/2015MNRAS.454..380B/abstract

## VETTAM
VETTAM uses a variable Eddington tensor method to calculate the radiation field at each location
on the FLASH grid. 

## Fervent


