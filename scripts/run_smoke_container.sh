#!/bin/sh
set -eu
ulimit -c 0

image="${1:-cmp-public-analysis:review}"
image_id="$(docker image inspect --format '{{.Id}}' "$image" 2>/dev/null)" || {
  printf '%s\n' 'CONTAINER_IMAGE_NOT_FOUND' >&2
  exit 2
}
case "$image_id" in sha256:*) ;; *) printf '%s\n' 'CONTAINER_IMAGE_INVALID' >&2; exit 2 ;; esac

root="$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd -P)"
work="$(mktemp -d)"
cleanup() { rm -rf "$work"; }
trap cleanup EXIT HUP INT TERM
chmod 0777 "$work"

run() {
  docker run --rm --network=none --read-only --ulimit core=0 \
    --tmpfs /tmp:rw,noexec,nosuid,nodev,size=1g \
    -e LC_ALL=C -e LANG=C -e TZ=UTC -e R_ENVIRON_USER=/dev/null -e R_PROFILE_USER=/dev/null \
    -v "$root:/analysis:ro" -v "$work:/work:rw" -w /analysis "$image_id" "$@"
}

run Rscript --vanilla -e 'expected <- c(survival="3.8-6", rms="8.1-1", Hmisc="5.2-6"); paths <- vapply(names(expected), find.package, ""); actual <- vapply(paths, function(x) read.dcf(file.path(x, "DESCRIPTION"), fields="Version")[[1L]], ""); stopifnot(getRversion() == "4.4.2", identical(unname(actual), unname(expected)), all(startsWith(paths, "/opt/cmp-library/"))); suppressPackageStartupMessages(library(rms)); stopifnot(is.function(Hmisc::rcspline.eval)); cat("VERSION_PROBE_PASS\n")'
run Rscript --vanilla tests/run_tests.R
run env CMP_SMOKE_CHECKSUM_FILE=/work/smoke-1.sha Rscript --vanilla scripts/smoke_test.R
run env CMP_SMOKE_CHECKSUM_FILE=/work/smoke-2.sha Rscript --vanilla scripts/smoke_test.R
cmp "$work/smoke-1.sha" "$work/smoke-2.sha"
printf 'CONTAINER_SMOKE_PASS image=%s\n' "$image_id"
