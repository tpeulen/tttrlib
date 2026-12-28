#!/bin/sh
# HDF5 for the macOS builds of CI, at `brew --prefix hdf5`.
#
# On Apple silicon that is Homebrew's package. Homebrew has none for Intel Macs any more:
# `brew install hdf5` compiles gcc there first, for hours. The C library is all that tttrlib
# needs, so it is built from the release of the HDF Group, in the version Homebrew has, with
# the filters the Windows build has (zlib, no szip).
set -e
VERSION=2.3.1
SHA256=83775fe2e37f50d49ad4b18a60a86158fe2641b2473cb209206f8da042aa86bc

if [ "${HDF5_ARCH:=$(uname -m)}" = arm64 ]; then
    brew install hdf5 || brew upgrade hdf5
    exit
fi

PREFIX="${1:-$(brew --prefix)/opt/hdf5}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
curl -fsSL --retry 5 -o hdf5.tar.gz \
    "https://github.com/HDFGroup/hdf5/releases/download/$VERSION/hdf5-$VERSION.tar.gz"
echo "$SHA256  hdf5.tar.gz" | shasum -a 256 -c -
tar xzf hdf5.tar.gz
# WITH_INSTALL_NAME: the library is found by its path, as Homebrew's is; delocate copies it
# into the wheel from there.
cmake -S "hdf5-$VERSION" -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_OSX_ARCHITECTURES="$HDF5_ARCH" -DHDF5_BUILD_WITH_INSTALL_NAME=ON \
    -DBUILD_SHARED_LIBS=ON -DBUILD_STATIC_LIBS=OFF -DBUILD_TESTING=OFF \
    -DHDF5_BUILD_TOOLS=OFF -DHDF5_BUILD_EXAMPLES=OFF -DHDF5_BUILD_HL_LIB=OFF \
    -DHDF5_ENABLE_ZLIB_SUPPORT=ON -DHDF5_ENABLE_SZIP_SUPPORT=OFF
cmake --build build --parallel "$(sysctl -n hw.ncpu)"
cmake --install build
