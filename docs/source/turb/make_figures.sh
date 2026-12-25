#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp"/turb.{aux,log,pdf}; rmdir "$tmp"' EXIT
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$tmp" turb.tex
page=1
for name in mlt_gradients tdc_decay tdc_roots tdc_flow; do
    pdftoppm -png -singlefile -r 216 -f "$page" -l "$page" "$tmp/turb.pdf" "$name"
    page=$((page+1))
done
