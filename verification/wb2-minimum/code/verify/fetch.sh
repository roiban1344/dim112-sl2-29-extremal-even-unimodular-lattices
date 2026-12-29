#!/usr/bin/env bash
# Fetch the release assets of certificates/Wb2 (109.3 MB) into certificates/Wb2/assets and check them against
# certificates/Wb2/assets.SHA256SUMS. Only the files listed there are extracted. Status 0 only if every file is
# present with the listed hash.
#   bash code/verify/fetch.sh                 download wb2-assets.tar from the release of this repository
#   bash code/verify/fetch.sh FILE.tar        use a copy of wb2-assets.tar that is already on disk
# WB2_ASSETS_URL overrides the download address.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../../certificates/Wb2"
URL=${WB2_ASSETS_URL:-https://github.com/roiban1344/dim112-sl2-29-extremal-even-unimodular-lattices/releases/download/wb2-assets-v1/wb2-assets.tar}
names=$(awk '{print $2}' assets.SHA256SUMS)
if sha256sum --quiet -c assets.SHA256SUMS >/dev/null 2>&1; then
  echo "certificates/Wb2/assets: all $(wc -l < assets.SHA256SUMS) files present with the listed sha256"
  exit 0
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ $# -ge 1 ]; then
  tarball=$(cd "$OLDPWD" && realpath "$1")
else
  echo "downloading $URL"
  curl -fL --retry 3 -o "$tmp/wb2-assets.tar" "$URL"
  tarball="$tmp/wb2-assets.tar"
fi
# shellcheck disable=SC2086
tar -x --no-same-owner --no-same-permissions -f "$tarball" -C "$tmp" $names
for name in $names; do
  mkdir -p "$(dirname "$name")"
  mv -f "$tmp/$name" "$name"
done
chmod u+x assets/enum/enum
sha256sum --quiet -c assets.SHA256SUMS
echo "certificates/Wb2/assets: all $(wc -l < assets.SHA256SUMS) files present with the listed sha256"
