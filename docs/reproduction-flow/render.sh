#!/usr/bin/env bash
# Render an SVG to a 2x PNG with headless Chrome:  bash render.sh file.svg
set -euo pipefail
svg="$1"; png="${svg%.svg}.png"
read -r W H < <(python3 -c "import re,sys; m=re.search(r'width=\"(\d+)\" height=\"(\d+)\"', open('$svg').read(2000)); print(m.group(1), m.group(2))")
rm -f "$png"
timeout 60 google-chrome --headless --no-sandbox --disable-gpu --disable-dev-shm-usage --user-data-dir=/tmp/chrome-prof \
  --hide-scrollbars --screenshot="$PWD/$png" --window-size=$W,$H --force-device-scale-factor=2 "file://$PWD/$svg" >/dev/null 2>&1 || true
test -s "$png" && echo "wrote $png (${W}x${H} at 2x)"
