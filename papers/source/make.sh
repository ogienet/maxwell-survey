#!/bin/bash
# Markdown -> Word -> page layout -> PDF. use: ./make.sh 1
set -e; cd "$(dirname "$0")"; n=$1; tmp=$(mktemp -d)
version=$(sed -n '3p' maxwell_$n.md | sed 's/ · .*//'); title=$(sed -n '1s/^# //p' maxwell_$n.md); roman=(x I II III IV V VI VII VIII IX X)
pandoc maxwell_$n.md -f markdown+smart+pipe_tables-implicit_figures --resource-path=. -t docx -o $tmp/a.docx
python3 layout.py $tmp/a.docx $tmp/maxwell_survey_$n.docx "Maxwell Survey ${roman[$n]}, ${version,}" "$title"
soffice --headless --convert-to pdf --outdir $tmp $tmp/maxwell_survey_$n.docx >/dev/null 2>&1
cp $tmp/maxwell_survey_$n.pdf ../maxwell_survey_$n.pdf; [ -n "$2" ] && cp $tmp/maxwell_survey_$n.docx "$2"; pdfinfo ../maxwell_survey_$n.pdf | grep -E "Pages|File size"
