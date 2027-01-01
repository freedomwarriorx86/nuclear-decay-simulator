#!/bin/bash
# Makes one file that runs on any recent Linux.
#   packaging/appimage.sh BUILD_FOLDER VERSION
# Build with -DCMAKE_INSTALL_PREFIX=/usr first. Needs Qt's qmake in the PATH.
set -euo pipefail

build=$1
version=${2//\//-}
tools=$build/appimage-tools
app=$build/AppDir

mkdir -p "$tools"
for name in linuxdeploy linuxdeploy-plugin-qt; do
    file=$tools/$name-x86_64.AppImage
    if [ ! -x "$file" ]; then
        curl -fsSL -o "$file" \
            "https://github.com/linuxdeploy/$name/releases/download/continuous/$name-x86_64.AppImage"
        chmod +x "$file"
    fi
done

rm -rf "$app"
DESTDIR=$app cmake --install "$build"

export APPIMAGE_EXTRACT_AND_RUN=1
# The names of the Wayland plugins depend on the version of Qt.
plugins=$("${QMAKE:-qmake}" -query QT_INSTALL_PLUGINS)/platforms
EXTRA_PLATFORM_PLUGINS=$(cd "$plugins" && printf '%s;' libqoffscreen.so libqwayland*.so)
export EXTRA_PLATFORM_PLUGINS
export LINUXDEPLOY_OUTPUT_VERSION=$version
"$tools/linuxdeploy-x86_64.AppImage" --appdir "$app" --plugin qt \
    --executable "$app/usr/bin/decay" \
    --desktop-file "$app/usr/share/applications/opendecay.desktop" \
    --icon-file "$app/usr/share/icons/hicolor/scalable/apps/opendecay.svg" \
    --output appimage
