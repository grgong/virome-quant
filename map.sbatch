#!/usr/bin/env bash
#SBATCH --job-name=vq_map
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
# Map all reads of each library to the vOTU panel, one array task per library:
#   N=$(awk 'NR>1 && NF' samples.tsv | wc -l)
#   sbatch --array=1-$N%20 map.sbatch samples.tsv panel_dir outdir
set -euo pipefail
SAMPLES=$1; PANEL=$2/panel.fa; OUT=$3

[ -s "$PANEL" ] || { echo "ERROR: missing or empty panel: $PANEL" >&2; exit 1; }
IFS=$'\t' read -r sample fq1 fq2 < <(awk -F'\t' -v OFS='\t' -v n="$SLURM_ARRAY_TASK_ID" '
    NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    NF {k++; if (k == n) {print $c["sample"], $c["fastq_1"], $c["fastq_2"]; exit}}' "$SAMPLES")
[ -n "${sample:-}" ] || { echo "ERROR: no sample for task $SLURM_ARRAY_TASK_ID in $SAMPLES" >&2; exit 1; }
[ -s "$fq1" ] || { echo "ERROR: missing or empty fastq_1: $fq1" >&2; exit 1; }
[ -s "$fq2" ] || { echo "ERROR: missing or empty fastq_2: $fq2" >&2; exit 1; }

mkdir -p "$OUT/map" "$OUT/fastp"
tmp=$(mktemp -d)
cleanup() {
    rc=$?
    if [ "$rc" -ne 0 ]; then
        [ -s "$tmp/fastp.log" ] && { echo "--- fastp log ---" >&2; tail -20 "$tmp/fastp.log" >&2; }
        [ -s "$tmp/mm2.log" ] && { echo "--- minimap2 log ---" >&2; tail -20 "$tmp/mm2.log" >&2; }
    fi
    rm -rf "$tmp"
}
trap cleanup EXIT

# Record flowcell:lane from the first Illumina read header for carry-over checks in count.py
lane=$( (set +o pipefail; gzip -cdfq "$fq1" | head -n 1 | awk -F: 'NF>=4 {print $3 ":" $4; exit}') )
printf '%s\n' "${lane:-NA}" > "$OUT/fastp/$sample.lane"

# Trimmed pairs stream interleaved straight into minimap2 (-ax sr detects interleaved pairs);
# primary alignments covering at least 80 % of the trimmed read are kept.
fastp -i "$fq1" -I "$fq2" --stdout \
    --detect_adapter_for_pe --trim_poly_g --low_complexity_filter --length_required 50 \
    -w "$SLURM_CPUS_PER_TASK" -j "$OUT/fastp/$sample.json" -h /dev/null 2> "$tmp/fastp.log" |
    minimap2 -ax sr -t "$SLURM_CPUS_PER_TASK" "$PANEL" - 2> "$tmp/mm2.log" |
    samtools view -u -F 0x904 -e '(qlen-sclen) >= 0.8*qlen' - |
    samtools sort -@ 2 -o "$tmp/out.bam" -

read -r raw passed < <(python3 -c 'import json, sys; s = json.load(open(sys.argv[1]))["summary"]; print(s["before_filtering"]["total_reads"], s["after_filtering"]["total_reads"])' \
    "$OUT/fastp/$sample.json")
[ "$raw" -gt 0 ] && [ "$passed" -gt 0 ] || { echo "ERROR: fastp read $raw reads, passed $passed" >&2; exit 1; }
mapped=$(grep -oE 'mapped [0-9]+ sequences' "$tmp/mm2.log" | awk '{s += $2} END {print s+0}')
[ "$mapped" -eq "$passed" ] || { echo "ERROR: minimap2 processed $mapped reads, fastp passed $passed" >&2; exit 1; }

mv "$tmp/out.bam" "$OUT/map/$sample.bam"
echo "[$sample] raw=$raw passed=$passed mapped_panel=$(samtools view -c "$OUT/map/$sample.bam") lane=${lane:-NA}"
