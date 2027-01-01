#!/bin/sh
# Usage: release-notes.sh x.y.z
# Prints the NEWS.md section of a version, or fails if there is none. Wrapped
# lines are joined because GitHub shows every line break in a release.
awk -v head="## combatrefql [$1] (" '
  function flush() { if (text != "") print text; text = "" }
  /^## / || /^\[Unreleased\]:/ { flush(); on = index($0, head) == 1; next }
  !on { next }
  /^ *(#|- |\||$)/ { flush(); if ($0 == "") { if (found) print "" } else text = $0
    if ($0 != "") found = 1; next }
  { sub(/^ +/, ""); text = text (text == "" ? "" : " ") $0; found = 1 }
  END { flush(); if (!found) exit 1 }
' NEWS.md || { echo "NEWS.md has no section for version $1" >&2; exit 1; }
