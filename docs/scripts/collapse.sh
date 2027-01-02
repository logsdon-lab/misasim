#!/bin/bash

set -euo pipefail

ref="test/data/HG002_chr10_cens.fa.gz"
new="out.fa"
err="out.bed"
seed=1998

./target/release/misasim collapse -i "${ref}" -n 10 -l 50000 -s "${seed}" -g "^(?<chr>.*?)_.*?$" -b "${err}" > "${new}"
samtools faidx "${new}"
./test/data/make_nucflag_plot.sh "${ref}" "${new}" "${err}" "${seed}"
