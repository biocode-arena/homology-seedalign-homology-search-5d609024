#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CXX=${CXX:-g++}
"$CXX" -O3 -std=c++17 -pthread -o "$DIR/seedalign" "$DIR/src/main.cpp"
