#!/bin/zsh
# Build the bundled breseq engine (breseq + gdtools + bowtie2 + R) into ./.engine
#
# Notes for macOS 27:
#  * CONDA_OVERRIDE_OSX is needed because the solver does not yet recognise
#    macOS 27 and reports the __osx virtual package as missing.
#  * Use `conda`, not `mamba` 2.8.x: mamba fails with
#    "Could not codesign executable: Broken pipe" while linking arm64 binaries.
set -euo pipefail
cd "${0:A:h}/.."

BRESEQ_VERSION="${BRESEQ_VERSION:-0.40.1}"
export CONDA_OVERRIDE_OSX="${CONDA_OVERRIDE_OSX:-15.0}"
export CONDA_SUBDIR=osx-arm64

rm -rf .engine
conda create -y -q -p ./.engine -c conda-forge -c bioconda --override-channels \
  "breseq=${BRESEQ_VERSION}" bowtie2 r-base

conda list -p ./.engine --explicit > packaging/engine-lock.txt
./.engine/bin/breseq --version | grep -m1 breseq
./.engine/bin/bowtie2 --version | head -1
./.engine/bin/Rscript --version
