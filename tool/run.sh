#!/bin/sh
# Lodestone entry point: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$DIR/bin/lodestone" ]; then
    sh "$DIR/build.sh" >/dev/null
fi
exec "$DIR/bin/lodestone" "$1" "$2" "$3" "$4"
