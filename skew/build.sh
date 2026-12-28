#!/bin/sh
set -eu
cd "$(dirname "$0")"
py_bin="${PY:-python3}"
tmp=tmp/pdfs
mkdir -p "$tmp" output/pdf
tex() {
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$tmp" -jobname=main '\def\RunningHeader{1}\input{main.tex}' > "$tmp/engine.log" || { tail -25 "$tmp/engine.log"; exit 1; }
}
tex
biber --output-directory "$tmp" "$tmp/main" > "$tmp/bib.log" || { tail -25 "$tmp/bib.log"; exit 1; }
tex
tex
"$py_bin" stamp.py
