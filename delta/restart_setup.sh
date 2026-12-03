#!/bin/bash
shopt -s nullglob
for d in ./*_setup/; do
  ( cd "$d" && sh launch_md.sh ) || echo "FAILED $d"
done
