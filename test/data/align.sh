#!/bin/bash

set -euo pipefail

ref="${1}";
sim_ref="${2}"
seed="${3}"

reads="reads.fq.gz"
bam="asm.bam"
calls="calls.bed"
err="truth.bed"
if [[ ! -f "${reads}" ]]; then
    badread simulate -r "${ref}" -q 30x -t8 -s "${seed}" | bgzip > "${reads}"
fi

if [[ ! -f "${bam}" ]]; then
    minimap2 -ax lr:hqae -t 8 -I 8G --eqx "${sim_ref}" "${reads}" \
        | samtools view -F 2308 -u - \
        | samtools sort -o "${bam}"
    samtools index "${bam}"
fi

nucflag call -x ont_r10 -f "${sim_ref}" -d plots -i "${bam}" -o "${calls}" \
    --overlap_calls --tracks "${err}" --add_builtin_tracks mapq
