#!/bin/sh
# Build Lodestone.  Run from anywhere; the binary lands in mapper/bin.
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DIR"
mkdir -p bin
CXX=${CXX:-g++}
SRC="src/main.cpp src/engine.cpp src/seedindex.cpp src/sw.cpp src/fastx.cpp src/fastgz.cpp \
     src/reference.cpp src/longmap.cpp"
FLAGS="-O3 -std=c++17 -pthread -DNDEBUG -fno-strict-aliasing -w"
if ! $CXX $FLAGS -flto -o bin/lodestone $SRC 2>"$DIR/build.log"; then
    echo "lodestone: -flto build failed, retrying without it" >&2
    $CXX $FLAGS -o bin/lodestone $SRC
fi
echo "built $DIR/bin/lodestone"
