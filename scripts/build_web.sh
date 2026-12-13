#!/bin/bash
# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT
# Build the static web app in web/: self-hosted Pyodide core + zipped panmer package.
# Usage: scripts/build_web.sh            (then serve web/ with any static server)
set -euo pipefail
cd "$(dirname "$0")/.."
PYODIDE_VERSION=314.0.7

if [ ! -f web/pyodide/.version ] || [ "$(cat web/pyodide/.version)" != "$PYODIDE_VERSION" ]; then
  rm -rf web/pyodide && mkdir -p web/pyodide
  tmp=$(mktemp -d)
  gh release download "$PYODIDE_VERSION" -R pyodide/pyodide \
     -p "pyodide-core-$PYODIDE_VERSION.tar.bz2" -D "$tmp"
  tar -xjf "$tmp/pyodide-core-$PYODIDE_VERSION.tar.bz2" -C "$tmp"
  cp "$tmp"/pyodide/{pyodide.js,pyodide.mjs,pyodide.asm.mjs,pyodide.asm.wasm,python_stdlib.zip,pyodide-lock.json,package.json} web/pyodide/
  echo "$PYODIDE_VERSION" > web/pyodide/.version
  rm -rf "$tmp"
fi

rm -f web/panmer.zip
python3 - <<'PY'
import zipfile, pathlib
with zipfile.ZipFile('web/panmer.zip', 'w', zipfile.ZIP_DEFLATED) as z:
    for p in sorted(pathlib.Path('panmer').rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts:
            z.write(p)
PY
VER=$(python3 -c "import panmer; print(panmer.__version__)")
echo "$VER" > web/VERSION

# Stamp the version onto the assets the page loads. GitHub Pages serves them with
# cache-control: max-age=600 under unchanging names, so without this a visitor can
# keep an old app.js/style.css after a release. The substitutions are idempotent.
sed -i -E "s@(href=\"style\.css)(\?v=[^\"]*)?\"@\1?v=$VER\"@g" web/index.html
sed -i -E "s@(src=\"app\.js)(\?v=[^\"]*)?\"@\1?v=$VER\"@g" web/index.html
sed -i -E "s@(new URL\('worker\.js)(\?v=[^']*)?'@\1?v=$VER'@g" web/app.js

du -sh web/pyodide web/panmer.zip
