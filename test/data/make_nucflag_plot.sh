#!/bin/bash
# Generate nucflag plot for simulated misassemblies

set -euxo pipefail

# fa.gz
ref="${1}";
# fa and errs
sim_ref="${2}"
sim_ref_calls="${3}"
seed="${4:-87871234}"

# Redo alignment if not same sim_ref
sim_ref_bname=$(basename "${sim_ref}" .fa)

reads="reads.fq.gz"
bam="${sim_ref_bname}.bam"
plots="${sim_ref_bname}_plots"
calls="${sim_ref_bname}_calls.bed"

if [[ ! -f "${reads}" ]]; then
    badread simulate -r "${ref}" -q 30x -t8 -s "${seed}" | bgzip > "${reads}"
fi

if [[ ! -f "${bam}" ]]; then
    minimap2 -ax lr:hqae -t 8 -I 8G --eqx "${sim_ref}" "${reads}" \
        | samtools view -F 2308 -u - \
        | samtools sort -o "${bam}"
    samtools index "${bam}"
fi

nucflag call -x ont_r10 -f "${sim_ref}" -d "${plots}" -i "${bam}" -o "${calls}" \
    --overlap_calls --tracks "${sim_ref_calls}"
