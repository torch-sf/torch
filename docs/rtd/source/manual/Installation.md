# Detailed Installation Guide

## VETTAM

VETTAM requires PETSC version 3.19.x. You can use a module if available, or download and install it with the following steps:
```
wget https://ftp.mcs.anl.gov/pub/petsc/release-snapshots/petsc-3.19.6.tar.gz
cd petsc-3.19.6
./configure --with-cc=mpicc --with-cxx=mpic++ --with-fc=mpif90
```
Then use the make command that petsc tells you to use after configure. It should look something like this:

```
make PETSC_DIR=/path/to/petsc-3.19.6 PETSC_ARCH=arch-linux-c-debug all
make PETSC_DIR=/path/to/petsc-3.19.6 PETSC_ARCH=arch-linux-c-debug check
```

Once you have petsc installed/loaded, define the following environment variables. These must be defined in your run script as well.
```
export PETSC_DIR=/path/to/petsc-3.19.x
export PETSC_ARCH=arch-linux-c-debug
export LD_LIBRARY_PATH=$PETSC_ARCH/lib:$LD_LIBRARY_PATH
```

Note that installing Petsc only works with Python 3.11 or less. This version of python is only needed once to install Petsc on your machine. If you want to use a newer version of Python with Torch, here are instructions to make a Python 3.11 environment specifically for installing Petsc. 

Run:
```
wget https://www.python.org/ftp/python/3.11.8/Python-3.11.8.tgz
tar -xzf Python-3.11.8.tgz
cd Python-3.11.8
./configure --prefix=$HOME/python-3.11 --enable-optimizations
make -j
make install
```
Now python lives in `$HOME/python-3.11`.

Create a specific venv with this version with:

`$HOME/python-3.11/bin/python3.11 -m venv python3.11-petsc`

Then activate this environment, install Petsc, and deactivate the environment.

Compiling VETTAM:

In the FLASH Makefile.h:
- Add ``` -I${PETSC_ARCH}/include -I${PETSC_DIR}/include -L${PETSC_ARCH}/lib -lpetsc ``` to ``` FFLAGS_OPT```.
- Add LIB_PETSC  = -L${PETSC_ARCH}/lib -lpetsc -lz

In amuse/src/community/flash/Makefile.h:
- Add ``` -I${PETSC_ARCH}/include -I${PETSC_DIR}/include -L${PETSC_ARCH}/lib -lpetsc ``` to ``` FCFLAGS```.

Finally, in the setup step of the FLASH compilation, replace ```+rayPE``` with ```+vettam```. For example:

```
./setup Cube -auto -3d +amuseusm +amusemg +vettam +handcnew +amusesinksandstars +amusewinds +enerinj +supportppmupwind +pm4dev +cube16 -maxblocks=100
```
