#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
if [ ! -f "$root/tests/install_source_packages.sh" ]; then
  printf 'INSTALL_LOOP_MISSING\n'
  exit 1
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/source" "$tmp/library"
printf '%s\n' 'x  first.tar.gz' 'x  second.tar.gz' 'x  third.tar.gz' > "$tmp/install.sha256"
cat > "$tmp/install-one" <<'EOF'
#!/bin/sh
printf '%s\n' "$(basename "$2")" >> "$INSTALL_LOG"
[ "$(basename "$2")" != second.tar.gz ]
EOF
chmod +x "$tmp/install-one"

status=0
INSTALL_ONE="$tmp/install-one" INSTALL_LOG="$tmp/log" \
  sh "$root/tests/install_source_packages.sh" "$tmp/library" "$tmp/source" \
    "$tmp/install.sha256" || status=$?
[ "$status" -ne 0 ]
[ "$(sed -n '$=' "$tmp/log")" -eq 2 ]
! grep -q 'third.tar.gz' "$tmp/log"
printf 'install-fail-fast: OK\n'
