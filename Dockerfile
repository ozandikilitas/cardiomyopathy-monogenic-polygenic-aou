FROM --platform=linux/amd64 r-base:4.4.2@sha256:cdeeabb201527cabe0b045ff805d27a7108d79eb72dc21760a40f1d07d187563

ARG DEBIAN_SNAPSHOT=20250224T000000Z
ENV LC_ALL=C \
    LANG=C \
    TZ=UTC \
    R_LIBS_SITE=/opt/cmp-library \
    R_LIBS_USER=/opt/no-user-library \
    R_ENVIRON_USER=/dev/null \
    R_PROFILE_USER=/dev/null

RUN rm -f /etc/apt/sources.list.d/* && \
    printf '%s\n' \
      "deb [check-valid-until=no] http://snapshot.debian.org/archive/debian/${DEBIAN_SNAPSHOT} trixie main" \
      "deb [check-valid-until=no] http://snapshot.debian.org/archive/debian-security/${DEBIAN_SNAPSHOT} testing-security main" \
      > /etc/apt/sources.list && \
    apt-get -o Acquire::Check-Valid-Until=false update && \
    apt-get install -y --no-install-recommends \
      build-essential gfortran pkg-config libicu-dev libuv1-dev ca-certificates curl tzdata && \
    rm -rf /var/lib/apt/lists/*

COPY source-packages.tsv source-install-order.sha256 /opt/
COPY tests/install_source_packages.sh /opt/install_source_packages.sh

RUN set -eu; \
    mkdir -p /tmp/r-src /opt/cmp-library && \
    tab="$(printf '\t')" && \
    while IFS="$tab" read -r order package version filename url sha; do \
      [ "$order" = order ] && continue; \
      url="http://${url#https://}"; \
      curl --fail --location --retry 5 --retry-all-errors --output "/tmp/r-src/$filename" "$url"; \
    done < /opt/source-packages.tsv && \
    cd /tmp/r-src && \
    sha256sum --check /opt/source-install-order.sha256 && \
    while read -r sha filename; do gzip -t "$filename"; done < /opt/source-install-order.sha256

RUN set -eu; \
    sh /opt/install_source_packages.sh /opt/cmp-library /tmp/r-src /opt/source-install-order.sha256 && \
    Rscript --vanilla -e 'm <- read.delim("/opt/source-packages.tsv", check.names=FALSE); paths <- vapply(m$package, find.package, ""); stopifnot(all(startsWith(paths, "/opt/cmp-library/"))); actual <- vapply(paths, function(x) read.dcf(file.path(x, "DESCRIPTION"), fields="Version")[[1L]], ""); stopifnot(getRversion() == "4.4.2", identical(unname(actual), m$version)); suppressPackageStartupMessages(library(rms)); f <- Hmisc::rcspline.eval; stopifnot(is.function(f), ncol(f(seq(-2, 2, length.out=101), nk=3, inclx=TRUE)) >= 2L); cat("version-path-and-namespace probe: OK\n")' && \
    rm -rf /tmp/r-src && \
    chmod -R a-w /opt/cmp-library

RUN useradd --create-home --uid 10001 analyst
COPY . /opt/public-analysis
RUN chown -R root:root /opt/public-analysis && chmod -R a-w /opt/public-analysis

USER analyst
WORKDIR /opt/public-analysis
CMD ["Rscript", "--vanilla", "scripts/smoke_test.R"]
