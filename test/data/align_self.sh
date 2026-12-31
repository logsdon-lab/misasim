#!/bin/bash

set -euo pipefail

wd=$(dirname "${0}")
fa="${wd}/HG002_chr10_cens.fa.gz"
paf="${wd}/HG002_chr10_cens.paf"

minimap2 -c --eqx -t 4 -x asm5 \
    <(samtools faidx "${fa}" chr10_MATERNAL:37636679-44078637) \
    <(samtools faidx "${fa}" chr10_PATERNAL:37652706-43850065) > "${paf}"
