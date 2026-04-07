#!/usr/bin/env bash
set -euo pipefail

# 使い方チェック
if [ "$#" -ne 1 ]; then
  echo "Usage: $0 input.pdf" >&2
  exit 1
fi

input_pdf="$1"

if [ ! -f "$input_pdf" ]; then
  echo "Error: file not found: $input_pdf" >&2
  exit 1
fi

# ディレクトリ・ベース名を取得
dir="$(cd "$(dirname "$input_pdf")" && pwd)"
base="$(basename "$input_pdf" .pdf)"

tmp_svg="${dir}/${base}.tmp-bgfix.svg"

echo ">> Export PDF -> SVG: $tmp_svg"
inkscape "$input_pdf" \
  --export-type=svg \
  --export-filename="$tmp_svg"

echo ">> Replace white fills with transparent in SVG"
# macOS の sed は -i の直後に '' が必要（バックアップなしの意味）
sed -i '' 's/fill:#ffffff/fill:none/gI' "$tmp_svg"

echo ">> Export SVG -> PDF (overwrite original)"
inkscape "$tmp_svg" \
  --export-type=pdf \
  --export-filename="$input_pdf"

echo ">> Cleanup tmp svg"
rm -f "$tmp_svg"

echo "Done: $input_pdf updated with transparent background (where fill:#ffffff was used)."
