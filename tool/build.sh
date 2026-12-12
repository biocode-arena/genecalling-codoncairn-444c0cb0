#!/bin/sh
set -eu
case "$0" in
    */*) cd -- "${0%/*}" ;;
esac
exec "${CXX:-g++}" -std=c++17 -O3 -DNDEBUG -pthread main.cpp -o codoncairn
