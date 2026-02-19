# README

## Compiling

Check out this repository and all submodules with

```
git clone --recurse-submodules git@github.com:eduardomgutierrez/bns_zoomin.git
```

The following instructions are intended to run on Aurora.

You can compile GSL with

```
cd bns_zoomin
bash ./batchtools/templates/athenak/aurora/install_gsl.sh gsl
export PATH=$PATH:$PWD/gsl/bin
```

Afterwards you can compile LORENE using these commands

```
bash ./batchtools/templates/lorene/download.sh
tar xf Lorene.tar && cd Lorene
bash ../batchtools/templates/lorene/config.sh
bash ../batchtools/templates/lorene/build.sh
cd ..
```

Finally, you can compile AthenaK

```
cd athenak
ln -s ../Lorene Lorene
mkdir build
cd build
source ../../batchtools/templates/athenak/aurora/environment.sh
bash ../../batchtools/templates/athenak/aurora/configure.sh -D PROBLEM=dyngr_zoomin
make -j8
```

## Running

### Zoom-in simulations

Create a new simulation folder and initialize it with batchtools

```
batchtools init \
              --exe $HOME/bns_zoomin/athenak/build/src/athena \
              --parfile $HOME/bns_zoomin/runs/zoom/n128.athinput \
              --batch $HOME/bns_zoomin/batchtools/templates/athenak/aurora/batch.sub
```

Copy the include directory:

```
mkdir BATCH/include
cd BATCH/include
(cd /lus/flare/projects/CompactBinaryMerger/dradice ; tar c zoomin_include) | \
        tar --strip-components=1 -x -v -f -
```

Run the simulation as usual

```
batchtools makesegment && batchtools submit
```
