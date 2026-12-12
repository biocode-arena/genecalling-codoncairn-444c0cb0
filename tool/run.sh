#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo "Usage: run.sh genome.fna out.gff3 threads" >&2
    exit 2
fi
case "$0" in
    */*) exec "${0%/*}/codoncairn" "$@" ;;
    *) exec ./codoncairn "$@" ;;
esac
