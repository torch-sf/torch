# Developer Guide

The Torch code is currently available on [GitHub](https://github.com/torch-sf/torch).

## FLASH source version control

Sometimes changes to the Torch version of the FLASH source will delete or move files
around. These types of changes do not always get caught by the relinking that we do
in install.sh and users are recommended to occasionally do a fresh install of their
FLASH source. Examples that are known to cause problems include deleting files or moving
a file from, e.g., src/flash/source/Simulation/SimulationMain/Cube to another location. 
Because install.sh will not remove any files, the original files will remain in a
user's local version of the FLASH source. In the case of files in sub-directories of
src/flash/source/Simulation/, these files take priority over files in other locations
so it is likely that a user accidentally uses outdated versions.

To solve issues related to this, it is possible to quickly re-extract the FLASH source
from the original tar file (resulting in a clean FLASH directory) with  
```
./install.sh --extract-flash
```
By default, this will create a backup of the 
current `$FLASH_DIR` and untar FLASH from `$FLASH_DIR/../FLASH4.6.2.tar.gz` (or whatever
version of FLASH we are currently using). Note that there is an option to specify which
tar file to use with
```
./install.sh --extract-flash --flash-tar path/to/FLASH4.6.2.tar.gz
```

In order for developers to inform users when they should re-extract their FLASH source,
`install.sh` will track what version of the FLASH source is currently installed in the Flash directory,
and what version the current Torch branch is expecting to use. 
This is done via the parameters
```
FLASH_VERSION="4.6.2"
FLASH_TORCH_VERSION="year-month-unique-version-description"
```
When `install.sh` runs and sets up Torch, it will save the `FLASH_TORCH_VERSION` parameter 
to a file saved inside FLASH_DIR. Then, every time `install.sh` runs it will compare the value of this
parameter in the FLASH_DIR to the version set inside `install.sh`. If they don't match, the user
will be asked to do a clean FLASH install. If a developer makes an update that requires a 
re-extraction, the `FLASH_TORCH_VERSION` parameter in `install.sh`
should be updated to describe this change. This ensures that users adopting this update will be advised to re-extract
their FLASH source. Please use a unique, descriptive identifier for this parameter.
It will be displayed as the reason why the user should update their FLASH source.


## Massive Star Cluster Simulations

Clouds with initial mass $\geq 10^6~\rm M_\odot$ are considered to be massive, and simulating the clusters that form from them requires special considerations. Here we provide a brief guide on how to simulate massive cluster formation in `Torch`.

### Mass Agglomeration

In massive clouds, the star formation efficiency will be between $80-100%$. This gives you an estimate of how many stars your cloud will form. A $10^6~\rm M_\odot$ cluster with a fully sampled IMF will easily produce over 1 million stars. It is highly recommended to use **mass agglomeration** in massive cluster simulations to reduce the computational load on the dynamics code. Torch has been run before with 800k stars, but it is very slow. Consider your science goals, how far you want to run your simulation, and what you want to study when deciding what your agglomeration mass should be. For example, if you want to get to gas expulsion, agglomerate stars such that your cluster will contain no more than ~250k particles. Another thing to consider is your feedback mass. If you choose an agglomeration mass of 4, you can have agglomerated stars with masses up to 8, so you must set your feedback mass above 8. 

>We recommend an agglomeration mass of $4\rm~M_\odot$, which will reduce the number of stars produced by $\sim80%$. 

### Feedback Mass

In massive cluster formation, there are so many massive stars that the feedback from low mass stars becomes negligible. Therefore, using a higher feedback mass cutoff reduces the computational load while only losing a small fraction of the total feedback energy budget. This is particularly important when using `FERVENT` for radiative feedbcak, as the time complexity scales as $O(N_\star^2)$.
>We recommend using a feedback mass of $20~\rm M_\odot$, and using `VETTAM` over `FERVENT`.

### Resolution

It can be tempting to start a high resolution run, but when massive stars flood the grid, your simulation will start to grind to a halt. 
>We recommend a smallest cell width $\Delta x\sim0.3~\rm pc$ to ensure the run progresses steadily when $>10^6\rm~K$ gas forms from stellar winds. 

### Mass Loading

There will be a lot of feedback stars, and therefore a lot of stellar winds. The temperature of the gas sets the timestep of your simulation, so it is important to limit the temperature of stellar wind bubbles with mass loading. 
> We recommend a mass loading target temperature of $10^6\rm~K$. You can consider going lower, but be mindful that the peak of the cooling curve is at $\sim 3\times10^5\rm~K$, so your winds may cool artificially fast. 

### Stellar Evolution

`SeBa` in `Torch` can take up to 30 minutes to complete a single evolution step when ran with $\gtrsim$ 100k stars. This is an ongoing issue that is being worked on. For now, the option to use interpolated values from a pre-tabulated `SeBa` steps is available. This is particularly useful for massive cluster formation, when simulations typically only run for 1 Myr or less. Stellar properties hardly change on this timescale.
> [OPTIONAL] If SeBa is your bottleneck, consider using static stellar evolution, available on the `feature/static-se` branch. 

### Initial Conditions

Very massive and dense clouds cannot be initialized in hydrostatic equilibrium. It is likely a pressure shockwave will form if your cloud isn't embedded in a high enough density medium. Extending the turbulent velocities to the entire box can also help with this. 
> We recommend using a high enough density ($100\rm~cm^{-3}$) ambient medium and applying the turbulent velocities to the entire domain if your initial cloud is very dense and unstable. 
