#! /usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

jupyter-book build .

# Interactive k3d figures are referenced by iframe (not via sphinx), so copy
# them into the built site by hand.
mkdir -p _build/html/images/k3d
cp -r images/k3d _build/html/images
