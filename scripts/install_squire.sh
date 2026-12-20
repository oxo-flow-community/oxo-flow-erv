#!/usr/bin/env bash
# Install SQuIRE 0.9.9.92 into an existing conda environment (python 2.7).
#
# Why not `conda install squire`: the bioconda recipe requires r-base 3.4.1,
# which needs icu 54 -- not published any more -- so the solve fails for
# everybody:
#
#   nothing provides icu 54.* needed by r-base-3.4.1-0
#
# The package is noarch and pure Python (Count.py only uses the standard
# library), and conda's own `install` step is unreliable on some hosts (a
# libmamba plugin error), so unpack the package directly into the prefix.
# envs/squire.yaml now also pip-installs the same upstream commit (885bf4d)
# during `conda env create`; this script remains the fallback for prefixes
# created without that pip step.
#
# Usage:
#   bash scripts/install_squire.sh <env-prefix>
#
# Find the prefix with `oxo-flow env list`, or create one yourself:
#   conda env create -f envs/squire.yaml -p /some/prefix
set -euo pipefail
cd "$(dirname "$0")/.."

PREFIX=${1:-${ENV_PREFIX:-}}
URL=${SQUIRE_URL:-https://conda.anaconda.org/bioconda/noarch/squire-0.9.9.92-pyhdfd78af_1.tar.bz2}
TARBALL=${TARBALL:-/tmp/squire-0.9.9.92.tar.bz2}

if [ -z "$PREFIX" ]; then
    echo "usage: $0 <env-prefix>   (find it with: oxo-flow env list)" >&2
    exit 1
fi
if [ ! -x "$PREFIX/bin/python" ]; then
    echo "not a conda environment: $PREFIX" >&2
    exit 1
fi

PYVER=$("$PREFIX/bin/python" -c 'import sys;print("python%d.%d" % sys.version_info[:2])')
SP="$PREFIX/lib/$PYVER/site-packages"
[ -d "$SP" ] || { echo "no site-packages under $PREFIX/lib/$PYVER" >&2; exit 1; }

echo "==> SQuIRE 0.9.9.92 -> $SP"
if [ ! -f "$TARBALL" ]; then
    curl -fL -o "$TARBALL" "$URL"
fi
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
tar xjf "$TARBALL" -C "$WORK"
cp -a "$WORK/site-packages/squire" "$SP/"
cp -a "$WORK"/site-packages/SQuIRE-*.dist-info "$SP/"

printf '#!/bin/sh\nexec %s/bin/python -c "import sys; from squire.cli import main; sys.exit(main())" "$@"\n' \
    "$PREFIX" > "$PREFIX/bin/squire"
chmod +x "$PREFIX/bin/squire"

echo "==> python 2 runtime helpers"
SQUIRE_PINS=(
    "pyfaidx==0.5.9.5"
    "six==1.16.0"
    "urllib3==1.25.8"
    "certifi==2019.9.11"
    "cryptography==2.8"
    "cffi==1.14.0"
    "pycparser==2.19"
    "enum34==1.1.10"
    "idna==2.9"
    "ipaddress==1.0.18"
    "pyOpenSSL==19.1.0"
    "PySocks==1.7.1"
)
if ! "$PREFIX/bin/python" -c "import pyfaidx, six, urllib3, certifi, cffi, cryptography, OpenSSL, enum, idna, ipaddress, socks" >/dev/null 2>&1; then
    "$PREFIX/bin/pip" install "${SQUIRE_PINS[@]}"
fi

echo -n "installed: "
"$PREFIX/bin/squire" --version
