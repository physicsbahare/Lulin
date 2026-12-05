#!/usr/bin/env bash
set -eu
base=$(cd "$(dirname "$0")" && pwd)
source "$base/iraf_env.sh"
export PYRAF_NO_DISPLAY=1
export PYRAF_CLCACHE_PATH=disable
exec "$base/pyraf-env/bin/python" "$@"
