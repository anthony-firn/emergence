#!/bin/sh
# Fetch the IHP SG13G2 standard-cell views the checks use (IHP Open PDK,
# Apache-2.0) at a pinned commit into a cache outside the repository, check
# their hashes and print the directory. Nothing from the PDK is committed.
# Files are checked in a temporary directory and only then moved into place.
set -eu
REV=e73adb4045731ddec21634146d536380057f6a26
DIR=${IHP_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/emergence-eda/ihp-sg13g2-$REV}
BASE=https://raw.githubusercontent.com/IHP-GmbH/IHP-Open-PDK/$REV/ihp-sg13g2/libs.ref/sg13g2_stdcell
HERE=$(cd "$(dirname "$0")" && pwd)
if command -v sha256sum >/dev/null; then SHA="sha256sum"; else SHA="shasum -a 256"; fi
if ! (cd "$DIR" 2>/dev/null && $SHA -c --quiet "$HERE/ihp.sha256" >/dev/null 2>&1); then
  mkdir -p "$DIR"
  TMP=$(mktemp -d "$DIR/.fetch.XXXXXX")
  trap 'rm -rf "$TMP"' EXIT
  for f in lib/sg13g2_stdcell_typ_1p20V_25C.lib verilog/sg13g2_stdcell.v verilog/sg13g2_udp.v cdl/sg13g2_stdcell.cdl; do
    curl -fsSL -o "$TMP/${f##*/}" "$BASE/$f"
  done
  (cd "$TMP" && $SHA -c --quiet "$HERE/ihp.sha256") >&2
  mv "$TMP"/* "$DIR"/
fi
echo "$DIR"
