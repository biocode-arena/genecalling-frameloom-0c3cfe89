#!/bin/sh
set -eu
case "$0" in
    */*) base=${0%/*} ;;
    *) base=. ;;
esac
if [ ! -x "$base/frameloom" ]; then
    "$base/build.sh"
fi
exec "$base/frameloom" "$@"
