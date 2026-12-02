#!/bin/bash
# Create the binary cache (X.dat.bin) of the deposition files of every instance in data/.
# Usage: ./convert_instances.sh [number of parallel jobs]   (default: number of CPUs)
# Run it after downloading/extracting the instances and compiling (./AS must exist).

cd "$(dirname "$0")"
JOBS=${1:-$(nproc)}

if [ ! -x ./AS ]; then echo "./AS not found: compile first (cmake . && make)"; exit 1; fi

# instance file -> coordinates file
coord_file() {
  case "$1" in
    data/TRT00X/TRT00?_*) echo "data/TRT00X/$(basename "$1" | cut -c1-6)-coord.txt" ;;
    data/Equidistantes/*) echo "data/Equidistantes/equidist-coord.txt" ;;
  esac
}
export -f coord_file

ls data/Equidistantes/equidist[0-9]*.txt data/TRT00X/TRT00?_[0-9][0-9].txt 2>/dev/null |
  xargs -P "$JOBS" -I{} bash -c '
    i={}; c=$(coord_file "$i")
    if ./AS --build-cache --file-dep="$i" --file-coord="$c" > /dev/null 2>&1; then echo "ok    $i"
    else echo "ERROR $i"; fi'
