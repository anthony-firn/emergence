#!/bin/sh
# Fetch the IHP SG13G2 standard-cell views the checks use (IHP Open PDK,
# Apache-2.0) at a pinned commit into a cache outside the repository, check
# their hashes and print the directory. Nothing from the PDK is committed.
set -eu
REV=e73adb4045731ddec21634146d536380057f6a26
DIR=${IHP_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/emergence-eda/ihp-sg13g2-$REV}
BASE=https://raw.githubusercontent.com/IHP-GmbH/IHP-Open-PDK/$REV/ihp-sg13g2/libs.ref/sg13g2_stdcell
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$DIR"
for f in lib/sg13g2_stdcell_typ_1p20V_25C.lib verilog/sg13g2_stdcell.v verilog/sg13g2_udp.v cdl/sg13g2_stdcell.cdl; do
  [ -s "$DIR/${f##*/}" ] || curl -fsSL -o "$DIR/${f##*/}" "$BASE/$f"
done
(cd "$DIR" && sha256sum -c --quiet "$HERE/ihp.sha256") >&2
echo "$DIR"
