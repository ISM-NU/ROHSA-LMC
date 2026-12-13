# Sourced by rohsa.slurm and build_rohsa.sh: which compiler builds ROHSA on Irgetas.
#
# Compiler upgrades move fits. The same source built with a newer GCC (the cluster
# default changed from 14 to 15) gives a different fit, about as far from the old one
# as a one-ulp change of the input. So cluster builds are pinned to one GCC and the
# build records which. Why and how to change the pin: docs/rohsa-build-reproducibility.md.
#
# To move the pin, edit the version here, rebuild and say so in the commit; every fit
# built afterwards differs from the earlier ones at the rounding level.
ROHSA_GCC_PINNED_VERSION=14.3.0

# EasyBuild module that provides that compiler. Override with ROHSA_GCC_MODULE=... in the
# environment; build_rohsa.sh then still refuses a compiler other than the pinned
# version unless ROHSA_ALLOW_GCC_MISMATCH=1 is set too.
: "${ROHSA_GCC_MODULE:=GCC/$ROHSA_GCC_PINNED_VERSION}"
