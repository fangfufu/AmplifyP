#!/usr/bin/env bash
# Build the Flet static site for local testing.
#
# Usage: ./build_web.sh
# Then open http://localhost:23455 in your browser.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Place dist *outside* src/ so flet publish never packages the previous
# build's app.tar.gz back into the new tarball.
DIST_DIR="${SCRIPT_DIR}/dist"

# Disable rich output/animations under CI
if [[ "${CI:-}" = "true" ]]; then
  export FLET_CLI_NO_RICH_OUTPUT=1
fi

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

echo "==> Clearing Python bytecode cache..."
find "${SCRIPT_DIR}/src" -name "__pycache__" -type d -exec rm -rf {} + 2>/dev/null || true

GIT_SHA=$(git rev-parse --short HEAD 2>/dev/null || echo "unknown")
GIT_FULL_SHA=$(git rev-parse HEAD 2>/dev/null || echo "unknown")
echo "GIT_SHA = \"${GIT_SHA}\"" > "${SCRIPT_DIR}/src/amplifyp/git_sha.py"
echo "GIT_FULL_SHA = \"${GIT_FULL_SHA}\"" >> "${SCRIPT_DIR}/src/amplifyp/git_sha.py"

echo "==> Building air-gapped static site..."
"${FLET_BIN}" publish "${SCRIPT_DIR}" \
  --distpath "${DIST_DIR}" \
  --no-cdn \
  --app-name "AmplifyP" \
  --app-short-name "AmplifyP" \
  --app-description "Simulate Polymerase Chain Reaction (PCR) and predict DNA amplification products." \
  --pwa-background-color "#FFFFFF" \
  --pwa-theme-color "#0175C2" \
  "$@"

# Clean up temporary git_sha.py
rm -f "${SCRIPT_DIR}/src/amplifyp/git_sha.py" || true

echo "==> Bundling Python dependencies for air-gapped web build..."
python "${SCRIPT_DIR}/scripts/bundle_web_deps.py" "${DIST_DIR}"


echo "==> Injecting browser unload warning script and git SHA..."
GIT_SHA=$(git rev-parse --short HEAD 2>/dev/null || echo "unknown")
echo "${GIT_SHA}" > "${DIST_DIR}/.git-sha"
python -c "
import pathlib
index_path = pathlib.Path('${DIST_DIR}/index.html')
if index_path.exists():
    content = index_path.read_text(encoding='utf-8')
    js_snippet = '<script>\nwindow.addEventListener(\"beforeunload\", (event) => {\n    event.preventDefault();\n    event.returnValue = \"\";\n});\nwindow.__APP_SHA__ = \"${GIT_SHA}\";\n</script>\n'
    if '</head>' in content and js_snippet not in content:
        content = content.replace('</head>', js_snippet + '</head>')
        index_path.write_text(content, encoding='utf-8')
        print('Successfully injected beforeunload script into index.html')
"
echo "==> Copying custom assets to dist..."
mkdir -p "${DIST_DIR}/images" "${DIST_DIR}/assets/images"
cp -R "${SCRIPT_DIR}/src/assets/images/"* "${DIST_DIR}/images/" || true
cp -R "${SCRIPT_DIR}/src/assets/images/"* "${DIST_DIR}/assets/images/" || true
cp "${SCRIPT_DIR}/src/assets/robots.txt" "${DIST_DIR}/robots.txt"

echo "==> Replacing Flet loading animation with app icon..."
mkdir -p "${DIST_DIR}/icons"
cp "${SCRIPT_DIR}/src/assets/images/icon.png" "${DIST_DIR}/icons/loading-animation.png"

echo "==> Build complete: ${DIST_DIR}"
echo "    To serve locally:"
echo "    python -m http.server 23455 -d ${DIST_DIR}"
