#!/usr/bin/env bash
# Sourced by proof.sh. `preflight PY FILE...` stops the script at once, before hours of
# computation, if PY cannot import numpy or a certificate file FILE is missing or differs from
# certificates/SHA256SUMS (each step checks the hashes again when it reads the files).
preflight() {
  local py="$1"; shift
  # shellcheck disable=SC2086
  if ! $py -I -c 'import numpy' >/dev/null 2>&1; then
    echo "'$py' cannot import numpy: install it (python3 -m pip install -r requirements-verify.txt, see README.md)" >&2
    exit 1
  fi
  local dir sha f want bad=()
  dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../certificates" && pwd)"
  if command -v sha256sum >/dev/null; then sha=(sha256sum); else sha=(shasum -a 256); fi
  for f in "$@"; do
    want=$(awk -v f="$f" '{n = $2; sub(/^\*/, "", n)} n == f {print $1}' "$dir/SHA256SUMS")
    if [ ! -f "$dir/$f" ] || [ -z "$want" ] || [ "$("${sha[@]}" "$dir/$f" | awk '{print $1}')" != "$want" ]; then
      bad+=("$f")
    fi
  done
  if [ ${#bad[@]} -gt 0 ]; then
    echo "certificates/: ${bad[*]}: missing or not the published file; copy it from verification.zip (see README.md)" >&2
    exit 1
  fi
}
