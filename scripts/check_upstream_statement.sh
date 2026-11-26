#!/usr/bin/env bash
# Check that the definition DirichletLNonvanishingRightOfHalf in lean/TwistedMoments/Bridge.lean
# is token-for-token the one in grh-lean's Statements.lean at the pinned commit.
set -euo pipefail
REV=72fead102f663d5c7a407964a13dc0cf9d977207
URL="https://raw.githubusercontent.com/lsernau/grh-lean/${REV}/grh/src/Statements.lean"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

curl -fsSL "$URL" -o "$TMP/Statements.lean"

extract() {  # print the def block (def line up to the next blank line), whitespace-normalised
  awk '/^def DirichletLNonvanishingRightOfHalf/{p=1} p&&/^[[:space:]]*$/{exit} p' "$1" | tr -s '[:space:]' ' '
}

UP="$(extract "$TMP/Statements.lean")"
OURS="$(extract "$HERE/lean/TwistedMoments/Bridge.lean")"
echo "upstream: $UP"
echo "ours:     $OURS"
if [ -n "$UP" ] && [ "$UP" = "$OURS" ]; then
  echo "PASS: definitions agree"
else
  echo "FAIL: definitions differ"; exit 1
fi
