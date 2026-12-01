#!/bin/sh
set -eu

library=$1
source_dir=$2
manifest=$3
install_one=${INSTALL_ONE:-"R CMD INSTALL"}

while read -r sha filename; do
  if [ "$install_one" = "R CMD INSTALL" ]; then
    R CMD INSTALL --library="$library" --no-multiarch --clean "$source_dir/$filename"
  else
    sh "$install_one" "$library" "$source_dir/$filename"
  fi
done < "$manifest"
