#!/bin/bash
# XSM Level-1 daily archives -> 1-min area-scaled Level-2 spectra (XSMDAS 2.0, CALDB 20261106).
# Usage: xsmdas=/path/to/xsmdas bash class_xrf/checks/xsm_level2.sh YYYYMMDD...
# Reads data/xsm/ch2_xsm_YYYYMMDD_v1.zip, writes data/xsm_level2/. Finished days are skipped.
: "${xsmdas:?set xsmdas to the XSMDAS 2.0 folder}"
export xsmdas PATH="$xsmdas/bin:$xsmdas/scripts:$PATH" LD_LIBRARY_PATH="$xsmdas/lib/"
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
OUT=$ROOT/data/xsm_level2
mkdir -p "$OUT"
for d in "$@"; do
  b=ch2_xsm_${d}_v1
  [ -s "$OUT/${b}_level2.pha" ] && { echo "skip $d"; continue; }
  W=$(mktemp -d)
  cd "$W" || exit 1
  # private parameter files, so that several days can run in parallel
  cp "$xsmdas"/pfiles/*.par "$W/"
  export PFILES=$W
  python3 -c "import zipfile, sys; zipfile.ZipFile(sys.argv[1]).extractall('.')" "$ROOT/data/xsm/$b.zip"
  R=$(dirname "$(find . -name '*_level1.fits')")
  H=$R/${b}_level1.hk
  S=$R/${b}_level1.sa
  xsmgtigen hkfile="$H" safile="$S" gtifile="$b.gti" filterfile="$xsmdas/pfiles/std_filterfile.dat" \
    usergtifile=- usesunang=yes clobber=yes > log 2>&1
  xsmgenspec l1file="$R/${b}_level1.fits" specfile="${b}_level2.pha" spectype=time-resolved tstart=0 tstop=0 \
    tbinsize=60 hkfile="$H" safile="$S" gtifile="$b.gti" genarf=no areascal=yes chantype=PI clobber=yes >> log 2>&1
  if [ -s "${b}_level2.pha" ]; then cp "${b}_level2.pha" "$OUT/"; echo "ok $d"; else echo "FAIL $d"; tail -5 log; fi
  cd /
  rm -rf "$W"
done
