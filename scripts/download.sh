#!/bin/bash

set -ex

export ASTERXSPACE="$PWD"
export WORKSPACE="$PWD/../workspace"
mkdir -p "$WORKSPACE"
cd "$WORKSPACE"

# Check out Cactus
wget https://raw.githubusercontent.com/gridaphobe/CRL/master/GetComponents
chmod a+x GetComponents
./GetComponents --no-parallel --shallow "$ASTERXSPACE/scripts/asterx.th"

cd Cactus

# Pin SpacetimeX to the commit this branch was built and tested with. Its dev
# branch has moved on to a newer CarpetX interface than the CarpetX branch
# named in asterx.th.
SPACETIMEX_COMMIT=c2cb96fbcff71be2b4ada535018cd810bb0f1e3a
git -C repos/SpacetimeX fetch --depth 1 origin "$SPACETIMEX_COMMIT"
git -C repos/SpacetimeX checkout --detach "$SPACETIMEX_COMMIT"

# Create a link to the AsterX repository
ln -s "$ASTERXSPACE" repos
# Create links for the AsterX thorns
mkdir -p arrangements/AsterX
pushd arrangements/AsterX
ln -s ../../repos/AsterX/* .
popd
