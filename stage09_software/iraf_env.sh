# Source from a colocated wrapper after assigning base to stage09_software.
export iraf="$base/ubuntu/root/usr/lib/iraf/"
export host="${iraf}unix/"
export hlib="${host}hlib/"
export hbin="${host}bin/"
export IRAFARCH=
export LD_LIBRARY_PATH="$base/ubuntu/root/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export LC_ALL=C
