#!/usr/bin/env bash
# From the repository root: bash data-raw/prepare-dotplot-alignments.sh
# BLASTN 2.16.0+; set BLASTN to the executable if it is outside PATH.
set -euo pipefail
blastn=${BLASTN:-blastn}
version=$("$blastn" -version)
if [[ "${version%%$'\n'*}" != "blastn: 2.16.0+" ]]; then
  echo "Use BLASTN 2.16.0+ to reproduce the archived dotplot comparisons." >&2
  exit 1
fi
sequences=(MT108731.1 MT118296.1 OQ646790.1 OR222515.1)
result=$(mktemp data-raw/dotplot-alignments.XXXXXXXX)
trap 'rm -f "$result"' EXIT
for query in "${sequences[@]}"; do
  for subject in "${sequences[@]}"; do
    "$blastn" -task megablast -query "examples/fasta/$query.fna" \
      -subject "examples/fasta/$subject.fna" -outfmt 6 >> "$result"
  done
done
mv "$result" data-raw/dotplot-all-pairs.tsv
