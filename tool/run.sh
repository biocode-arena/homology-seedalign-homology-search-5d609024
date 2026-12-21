#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$DIR/seedalign" ]; then
  sh "$DIR/build.sh"
fi
exec "$DIR/seedalign" "$1" "$2" "$3" "${4:-1}"
