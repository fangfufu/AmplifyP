#!/usr/bin/env bash
# Build the Flet Linux binary and package as tar.gz and AppImage.
#
# Usage: ./build_linux.sh [--install-deps]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

# Disable rich output and skip Flutter Doctor Android toolchain checks
export FLET_CLI_SKIP_FLUTTER_DOCTOR=1
if [[ "${CI:-}" = "true" ]]; then
  export FLET_CLI_NO_RICH_OUTPUT=1
fi

RESTORE_FLUTTER_ANDROID=false
if command -v flutter >/dev/null 2>&1; then
  FLUTTER_CFG="$(flutter config 2>&1 || true)"
  if [[ "${FLUTTER_CFG}" != *"enable-android: false"* ]]; then
    RESTORE_FLUTTER_ANDROID=true
    flutter config --no-enable-android >/dev/null 2>&1 || true
  fi
fi

cleanup() {
  if [[ "${RESTORE_FLUTTER_ANDROID:-false}" = "true" ]] && command -v flutter >/dev/null 2>&1; then
    flutter config --enable-android >/dev/null 2>&1 || true
  fi
}
trap cleanup EXIT INT TERM

# Source the virtual environment if it exists and is not already sourced
if [[ -z "${VIRTUAL_ENV:-}" ]] && [[ -d ".venv" ]]; then
  echo "==> Sourcing virtual environment..."
  # shellcheck disable=SC1091
  source .venv/bin/activate
fi

FLET_BIN="flet"
if [[ -n "${VIRTUAL_ENV:-}" ]]; then
  if [[ ! -x "${VIRTUAL_ENV}/bin/flet" ]]; then
    echo "==> Installing project dependencies into virtual environment..."
    pip install -e ".[dev]"
  fi
  FLET_BIN="${VIRTUAL_ENV}/bin/flet"
elif ! command -v flet >/dev/null 2>&1; then
  echo "Error: 'flet' command not found. Please activate a virtual environment or install dependencies." >&2
  exit 1
fi

INSTALL_DEPS=false
for arg in "$@"; do
  if [[ "$arg" = "--install-deps" ]]; then
    INSTALL_DEPS=true
  fi
done

if [[ "$INSTALL_DEPS" = true ]]; then
  echo "==> Installing system dependencies..."
  sudo apt-get update
  sudo apt-get install -y --no-install-recommends \
    binutils clang cmake llvm lld ninja-build pkg-config \
    libgtk-3-dev libsecret-1-0 libsecret-1-dev libunwind-dev \
    libasound2-dev libgstreamer1.0-dev \
    libgstreamer-plugins-base1.0-dev libgstreamer-plugins-bad1.0-dev \
    libmpv-dev mpv wget appstream
fi

echo "==> Generating Git SHA..."
python scripts/gen_git_sha.py

echo "==> Building Flet Linux binary..."
rm -rf build/linux build/AmplifyP
"${FLET_BIN}" build linux . -o build/linux --project AmplifyP --yes

echo "==> Moving build artefacts..."
mv build/linux build/AmplifyP

echo "==> Creating .desktop file..."
mkdir -p build/AmplifyP/usr/share/applications
cat << 'EOF' | sed 's/^ *//' > build/AmplifyP/io.github.fangfufu.amplifyp.desktop
[Desktop Entry]
Type=Application
Name=AmplifyP
Comment=Simulate Polymerase Chain Reaction (PCR) and predict DNA amplification products.
Exec=AmplifyP %U
Icon=AmplifyP
Categories=Science;
Terminal=false
EOF
cp build/AmplifyP/io.github.fangfufu.amplifyp.desktop build/AmplifyP/usr/share/applications/io.github.fangfufu.amplifyp.desktop

echo "==> Creating AppStream metadata..."
APP_VERSION="${VERSION:-$(python -c "import tomllib; print(tomllib.load(open('pyproject.toml', 'rb'))['project']['version'])")}"
APP_VERSION="${APP_VERSION#v}"
RELEASE_DATE="$(date -u +%Y-%m-%d)"
mkdir -p build/AmplifyP/usr/share/metainfo
cat << EOF > build/AmplifyP/usr/share/metainfo/io.github.fangfufu.amplifyp.appdata.xml
<?xml version="1.0" encoding="UTF-8"?>
<component type="desktop-application">
  <id>io.github.fangfufu.amplifyp</id>
  <metadata_license>FSFAP</metadata_license>
  <project_license>LicenseRef-MITNC-1.0</project_license>
  <name>AmplifyP</name>
  <summary>Simulate PCR and predict DNA amplification products</summary>
  <description>
    <p>
      AmplifyP is an open-source cross-platform program for simulating and
      testing polymerase chain reactions (PCRs). It can be used as a tool for
      designing primers by evaluating candidates, planning experiments, and
      teaching students about PCR.
    </p>
    <p>
      Supply the DNA sequences of one or more primers along with a target DNA
      sequence, and AmplifyP generates a map of the expected outcome, sequences
      of likely amplified fragments, and warnings about potential primer dimers.
    </p>
  </description>
  <launchable type="desktop-id">io.github.fangfufu.amplifyp.desktop</launchable>
  <url type="homepage">https://github.com/fangfufu/AmplifyP</url>
  <url type="bugtracker">https://github.com/fangfufu/AmplifyP/issues</url>
  <developer_name>Fufu Fang</developer_name>
  <content_rating type="oars-1.1" />
  <releases>
    <release version="${APP_VERSION}" date="${RELEASE_DATE}" />
  </releases>
</component>
EOF

echo "==> Copying icons..."
cp src/assets/images/icon.png build/AmplifyP/AmplifyP.png
cp src/assets/images/icon.png build/AmplifyP/.DirIcon

echo "==> Creating AppRun script..."
cat << 'EOF' | sed 's/^ *//' > build/AmplifyP/AppRun
#!/bin/sh
HERE="$(dirname "$(readlink -f "${0}")")"
export LD_LIBRARY_PATH="${HERE}/lib${LD_LIBRARY_PATH+:${LD_LIBRARY_PATH}}"
exec "${HERE}/AmplifyP" "$@"
EOF
chmod +x build/AmplifyP/AppRun

ARCH="$(uname -m)"
case "${ARCH}" in
  x86_64 | aarch64) ;;
  *)
    echo "Error: Unsupported Linux architecture: ${ARCH}" >&2
    exit 1
    ;;
esac
export ARCH
TARBALL_NAME="amplifyp-${APP_VERSION}-linux-${ARCH}.tar.gz"
APPIMAGE_NAME="${APPIMAGE_NAME:-amplifyp-${APP_VERSION}-${ARCH}.AppImage}"

echo "==> Packaging tarball..."
tar -czf "${TARBALL_NAME}" -C build AmplifyP

echo "==> Packaging as AppImage..."
APPIMAGETOOL="appimagetool-${ARCH}.AppImage"
if [[ ! -f "${APPIMAGETOOL}" ]]; then
  wget -q "https://github.com/AppImage/appimagetool/releases/download/continuous/${APPIMAGETOOL}" -O "${APPIMAGETOOL}.tmp"
  mv "${APPIMAGETOOL}.tmp" "${APPIMAGETOOL}"
  chmod +x "${APPIMAGETOOL}"
fi

# Ensure squashfs-root is clean before extraction
rm -rf squashfs-root
"./${APPIMAGETOOL}" --appimage-extract

APPIMAGE_ARGS=()
if [[ -n "${UPDATE_INFORMATION:-}" ]]; then
  APPIMAGE_ARGS+=("-u" "${UPDATE_INFORMATION}")
fi
./squashfs-root/AppRun "${APPIMAGE_ARGS[@]}" build/AmplifyP "${APPIMAGE_NAME}"

# Clean up extracted appimagetool dir and temporary flet build directories
rm -rf squashfs-root
rm -rf src/build src/dist
rm -f src/amplifyp/git_sha.py

echo "==> Build complete: ${TARBALL_NAME} and ${APPIMAGE_NAME}"
