#!/bin/zsh
# Build breseqy.app (Apple Silicon), then a DMG installer and a zip to share.
#   packaging/make_app.sh [--clean]
#
# The app is built and signed in a folder that iCloud Drive doesn't sync
# ($BRESEQY_BUILD, default ~/Library/Caches/breseqy-build): when Documents is
# synced, the file provider keeps adding Finder info to the bundle, which makes
# codesign fail. The DMG and zip (both keep the signature) go to ./dist/.
set -euo pipefail
cd "${0:A:h}/.."
PY=${BRESEQY_PY:-/Users/daniel/miniforge3/envs/breseqy-dev/bin/python}
OUT=${BRESEQY_BUILD:-$HOME/Library/Caches/breseqy-build}
VERSION=$("$PY" -c "import breseqy; print(breseqy.__version__)")

if [[ "${1:-}" == "--clean" ]]; then rm -rf "$OUT" build/engine_stage build/breseqy.icns; fi
mkdir -p "$OUT" dist build
if [[ ! -d .engine ]]; then packaging/build_engine.sh; fi
# rebuild the engine archive when the engine env changed
if [[ ! -f build/engine.tar.gz || .engine/conda-meta -nt build/engine.tar.gz ]]; then
  "$PY" packaging/build_engine_archive.py
fi
[[ -f build/breseqy.icns ]] || "$PY" packaging/make_icon.py
"$PY" packaging/collect_licenses.py
"$PY" -m PyInstaller --noconfirm --log-level ERROR --distpath "$OUT/dist" --workpath "$OUT/work" \
  packaging/breseqy.spec
APP="$OUT/dist/breseqy.app"
xattr -cr "$APP"
# ad-hoc signature so Apple Silicon will launch it (no Developer ID yet)
codesign --force --deep --sign - "$APP"
codesign --verify --deep --strict "$APP" && echo "signature OK"

# zip (for email / file sharing)
ZIP="dist/breseqy-$VERSION-arm64.zip"
rm -f "$ZIP"
ditto -c -k --sequesterRsrc --keepParent "$APP" "$ZIP"

# DMG: the app, a shortcut to Applications, and what to do if macOS blocks it
STAGE="$OUT/dmg"
rm -rf "$STAGE"
mkdir -p "$STAGE"
ditto "$APP" "$STAGE/breseqy.app"
ln -s /Applications "$STAGE/Applications"
cat > "$STAGE/If breseqy won't open.txt" <<'TXT'
Installing breseqy
==================

1. Drag "breseqy" onto the "Applications" folder in this window.
2. Open your Applications folder, RIGHT-click (or Control-click) breseqy and choose Open,
   then click Open again. You only need to do this the first time.
3. If macOS still says it can't be opened: open System Settings > Privacy & Security,
   scroll down, and click "Open Anyway" next to the message about breseqy.

This is needed because breseqy isn't registered with Apple (it is free lab software).
On first launch breseqy sets up its built-in copy of breseq (about 10 seconds).
To check everything works: Help > Test breseqy Installation.
The full guide is under Help > breseqy User Guide.
TXT
DMG="dist/breseqy-$VERSION-arm64.dmg"
rm -f "$DMG"
hdiutil create -quiet -volname "breseqy $VERSION" -srcfolder "$STAGE" -fs HFS+ -format UDZO -ov "$DMG"
rm -rf "$STAGE"
du -sh "$APP" "$ZIP" "$DMG"
echo "App: $APP"
echo "Share: $DMG  (or $ZIP)"
