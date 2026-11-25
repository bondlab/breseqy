#!/bin/zsh
# Build breseqy.app (Apple Silicon) and a signed zip to share.
#   packaging/make_app.sh [--clean]
#
# The app is built and signed in a folder that iCloud Drive doesn't sync
# ($BRESEQY_BUILD, default ~/Library/Caches/breseqy-build): when Documents is
# synced, the file provider keeps adding Finder info to the bundle, which makes
# codesign fail. The shareable zip (made with ditto, which keeps the signature)
# is written to ./dist/.
set -euo pipefail
cd "${0:A:h}/.."
PY=${BRESEQY_PY:-/Users/daniel/miniforge3/envs/breseqy-dev/bin/python}
OUT=${BRESEQY_BUILD:-$HOME/Library/Caches/breseqy-build}
VERSION=$("$PY" -c "import breseqy; print(breseqy.__version__)")

if [[ "${1:-}" == "--clean" ]]; then rm -rf "$OUT" build/engine_stage; fi
mkdir -p "$OUT" dist
if [[ ! -d .engine ]]; then packaging/build_engine.sh; fi
# rebuild the engine archive when the engine env changed
if [[ ! -f build/engine.tar.gz || .engine/conda-meta -nt build/engine.tar.gz ]]; then
  "$PY" packaging/build_engine_archive.py
fi
"$PY" -m PyInstaller --noconfirm --log-level ERROR --distpath "$OUT/dist" --workpath "$OUT/work" \
  packaging/breseqy.spec
APP="$OUT/dist/breseqy.app"
xattr -cr "$APP"
# ad-hoc signature so Apple Silicon will launch it (no Developer ID yet)
codesign --force --deep --sign - "$APP"
codesign --verify --deep --strict "$APP" && echo "signature OK"
ZIP="dist/breseqy-$VERSION-arm64.zip"
rm -f "$ZIP"
ditto -c -k --sequesterRsrc --keepParent "$APP" "$ZIP"
du -sh "$APP" "$ZIP"
echo "App: $APP"
echo "Share: $ZIP  (lab members unzip, then right-click > Open the first time)"
