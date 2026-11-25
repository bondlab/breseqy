#!/bin/zsh
# Launch breseqy from the source tree using the breseqy-dev conda env.
cd "${0:A:h}"
exec /Users/daniel/miniforge3/envs/breseqy-dev/bin/python -m breseqy "$@"
