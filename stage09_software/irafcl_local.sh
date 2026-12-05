#!/usr/bin/env bash
set -eu
base=$(cd "$(dirname "$0")" && pwd)
source "$base/iraf_env.sh"
exec "${iraf}bin/ecl.e" "$@"
