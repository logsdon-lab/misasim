#!/bin/bash

set -euo pipefail

ref="test/data/HG002_chr10_cens.fa.gz"
new="out_fdup.fa"
err="out_fdup.bed"
seed=1998

./target/release/misasim false-duplication -i "${ref}" -n 2 -l 500000 --max-duplications 1 -s "${seed}" -b "${err}" --as-contig > "${new}"
samtools faidx "${new}"
./test/data/make_nucflag_plot.sh "${ref}" "${new}" "${err}" "${seed}"
