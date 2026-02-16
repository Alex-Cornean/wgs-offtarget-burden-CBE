#!/usr/bin/env bash
set -euo pipefail

# Run from repo root
docker run --rm -u "$(id -u)":"$(id -g)" \
  -v "$PWD":"$PWD" -w "$PWD" \
  quay.io/biocontainers/circos:0.69.2--0 \
  circos -conf circos/circos.conf