#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
lean_bin=${LEAN4_BIN:-}
if [ -z "$lean_bin" ]; then
  if command -v lean >/dev/null 2>&1; then
    lean_bin=$(command -v lean)
  else
    lean_bin=/tmp/lean-math-selection-20261127.SZhNvf/lean-4.14.0-darwin_aarch64/bin/lean
  fi
fi
"$lean_bin" --version
for source in \
  lean/Quadrants.lean \
  lean/Reachability.lean \
  lean/Fans.lean \
  lean/AnglePair.lean \
  lean/ClassValue.lean \
  lean/Recursive.lean \
  lean/TwoStep.lean \
  lean/StableScale.lean \
  lean/RareEndpoint.lean; do
  echo "$source"
  "$lean_bin" --trust=0 "$source"
done
