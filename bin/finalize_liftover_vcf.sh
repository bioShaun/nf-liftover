#!/usr/bin/env bash
# Finalize one cached transanno result. Inputs are read-only (Nextflow stages symlinks).
set -euo pipefail
success=$1 rejected=$2 original=$3 source_fai=$4 target_fai=$5
mkdir -p out
index_vcf() {
    local options=()
    if awk '$2 > 536870912 {long_seq=1} END {exit !long_seq}' "$2"; then
        options=(-C)
    fi
    tabix "${options[@]}" -p vcf "$1"
}

out="out/$(basename "$success")"
reject_out="out/$(basename "$rejected")"
bcftools sort -Oz -T "$PWD/sort-success.XXXXXX" -o "$out" "$success"
gzip -dc "$rejected" | LC_ALL=C awk -F '\t' '
    BEGIN {OFS="\t"}
    /^#/ {print; next}
    {
        # Only repair the observed transanno 0.4.5 concatenations, in INFO.
        sub(/^PRFAILED_REASON=/, "PR;FAILED_REASON=", $8)
        sub(/;PRFAILED_REASON=/, ";PR;FAILED_REASON=", $8)
        sub(/^QC_SMOKE=1FAILED_REASON=/, "QC_SMOKE=1;FAILED_REASON=", $8)
        sub(/;QC_SMOKE=1FAILED_REASON=/, ";QC_SMOKE=1;FAILED_REASON=", $8)
        if ($8 !~ /(^|;)FAILED_REASON=[^;]+(;|$)/) {
            print "missing or malformed FAILED_REASON at rejected line " NR > "/dev/stderr"; exit 1
        }
        print
    }' | bcftools sort -Oz -T "$PWD/sort-rejected.XXXXXX" -o "$reject_out" -
index_vcf "$out" "$target_fai"
index_vcf "$reject_out" "$source_fai"
input_count=$(bcftools view -H "$original" | wc -l)
lifted_count=$(bcftools index -n "$out")
rejected_count=$(bcftools index -n "$reject_out")
echo "input=$input_count lifted=$lifted_count rejected=$rejected_count"
(( input_count == lifted_count + rejected_count ))
