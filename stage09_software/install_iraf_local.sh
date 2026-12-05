#!/usr/bin/env bash
# Ubuntu 24.04 amd64. Downloads and unpacks the Community IRAF packages.
# Run from a copy in a fresh stage09_software directory using Python 3.12.
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
mkdir -- "$base/ubuntu"
cd "$base/ubuntu"
apt-get download iraf=2.17.1-5build3 iraf-noao=2.17.1-5build3 iraf-dev=2.17.1-5build3 libcfitsio10t64=4.3.1-1.1build2
for package in ./*.deb; do
    dpkg-deb -x "$package" root
done
unpacked=$(realpath root)
for relative in dev/hosts dev/irafhosts unix/hlib/extern.pkg; do
    link="$unpacked/usr/lib/iraf/$relative"
    packaged_location=$(readlink "$link")
    ln -sfn "$unpacked$packaged_location" "$link"
done
python3.12 -m venv "$base/pyraf-env"
"$base/pyraf-env/bin/pip" install pyraf==2.2.4 astropy==8.0.3 matplotlib==3.11.2 scipy==1.18.1 numpy==2.5.5
