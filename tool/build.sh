#!/bin/sh
set -eu
cd "$(dirname "$0")"
# The harness prefix includes matching C++ headers and runtime libraries.
compiler=/opt/nbb-agent-env/bin/g++
if [ ! -x "$compiler" ]; then
    compiler=${CXX:-g++}
fi
"$compiler" -std=c++17 -O3 -DNDEBUG -pthread main.cpp -o frameloom
