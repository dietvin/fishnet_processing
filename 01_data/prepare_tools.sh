#!/bin/bash
set -euo pipefail

BASEDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${BASEDIR}/.env"

BINDIR="${BASEDIR}/../bin"

echo "Setting up Fishnet"
wget "https://github.com/dietvin/fishnet/releases/download/v0.4.1/fishnet-linux-x86_64.tar.gz" -O - | tar -xz -C "$BINDIR"

echo "Setting up f5c"
wget "https://github.com/hasindu2008/f5c/releases/download/v1.6/f5c-v1.6-binaries.tar.gz" -O - \
    | tar -xz \
    -C "${BINDIR}" \
    --transform="s|f5c-v1.6/f5c_x86_64_linux_cuda|f5c|" \
    "f5c-v1.6/f5c_x86_64_linux_cuda"

echo "Setting up Uncalled4"
"$MAMBA" create -y -n uncalled4_env python==3.10
"$MAMBA" run -n uncalled4_env pip install \
    "uncalled4==4.1.0" \
    "setuptools<70"

echo "Setting up Remora"
"$MAMBA" create -y -n remora_env python==3.10
"$MAMBA" run -n remora_env pip install \
    "ont-remora==3.3.0" \
    "numpy==1.26.4" \
    "pod5==0.3.39" \
    "tqdm==4.67.3"