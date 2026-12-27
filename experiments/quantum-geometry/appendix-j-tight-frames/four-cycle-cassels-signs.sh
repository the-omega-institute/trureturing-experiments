#!/bin/sh
# Build the patched descent of PARI/GP 2.15.4 and print the real signs of the
# kernel of the Cassels-Tate pairing on the twenty-four four-cycle bases.
# Usage: sh four-cycle-cassels-signs.sh /path/to/pari-2.15.4.tar.gz
# Needs gp 2.15.4 and its headers (Ubuntu 24.04: pari-gp, libpari-dev).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
tarball=$1
inc=${PARI_INCLUDE:-/usr/include/x86_64-linux-gnu}
echo "c3545bfee0c6dfb40b77fb4bbabaf999d82e60069b9f6d28bcb6cf004c8c5c0f  $tarball" | sha256sum -c -
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
tar -xzf "$tarball" -C "$work" pari-2.15.4/src/basemath/ellrank.c
cp "$work/pari-2.15.4/src/basemath/ellrank.c" "$work/casselssigns.c"
patch -s "$work/casselssigns.c" < "$here/four-cycle-cassels-signs.patch"
cc -O2 -fPIC -shared -I"$inc/pari" -I"$inc" -o "$work/casselssigns.so" "$work/casselssigns.c"
cd "$work"
cp "$here/four-cycle-cassels-signs.gp" .
gp -q four-cycle-cassels-signs.gp < /dev/null
