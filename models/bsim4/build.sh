#!/bin/sh
set -eu

if [ "$#" != 2 ]; then
    echo "usage: $0 <ngbuild-root> <output.a>" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$1" && pwd)
src=$root/src/src
inc=$root/build/src/include
dev=$src/spicelib/devices/bsim4
if ! grep -q '^#define PACKAGE_VERSION "47"$' "$inc/ngspice/config.h" ||
   ! grep -q 'BSIM4 4.8.3 released' "$dev/b4ld.c"; then
    echo 'expected a configured ngspice 47 source/build pair with BSIM4 4.8.3' >&2
    exit 1
fi
mkdir -p "$(dirname "$2")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Several ngspice headers re-include config.h without a guard. Disable
# the per-model OpenMP staging buffers on every inclusion.
mkdir "$tmp/ngspice"
printf '%s\n' '#include_next "ngspice/config.h"' '#undef USE_OMP' > "$tmp/ngspice/config.h"
compile() {
    target=$1
    shift
    if [ "${MIRCH_DEBUG:-0}" = 1 ]; then set -- -g "$@"; fi
    "${CC:-cc}" -std=gnu11 -O3 -fPIC -fvisibility=hidden -DHAVE_CONFIG_H \
        -I"$tmp" -I"$inc" -I"$src/include" -I"$dev" -include "$here/host.h" \
        -c "$@" -o "$tmp/$target.o"
}
compile adapter "$here/adapter.c"
for number in 8 5 6 7; do
    revision=v$number
    if [ "$number" = 8 ]; then revision=; fi
    dev=$src/spicelib/devices/bsim4$revision
    compile "revision$revision" "$here/revision.c" -DMIRCH_BSIM_REV="$number"
    for f in "" par mpar set temp check geo mdel ld acld noi; do
        unit=b4$revision$f
        compile "$unit" "$dev/$unit.c"
    done
done
"${AR:-ar}" rcs "$tmp/bsim4.a" "$tmp"/*.o
mv "$tmp/bsim4.a" "$2"
