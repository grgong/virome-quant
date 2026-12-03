"""Count reads per vOTU in each library with CoverM.

    python3 count.py samples.tsv panel_dir outdir

Reads must be at least 90 % identical to the vOTU (on top of >= 80 % read length aligned in
map.sbatch). A vOTU counts as present in a library when those reads cover at least 75 % of it
(Roux et al. 2017), otherwise its count is 0.

Metrics per library x vOTU:
  rpm           counted reads per million reads passing fastp
  rpm_nonviral  counted reads per million non-viral reads (reads_total minus total counted viral
                reads in that library), avoiding compositional compression in very high-titre samples
  pct_of_max_same_flowcell  this library's RPM as % of the highest RPM of that vOTU in another
                library sharing a flowcell (< 0.1 % flags potential sequencing carry-over)

Writes outdir/results/viral_long.tsv (every library x panel vOTU) and viral_rpm.tsv (all panel
vOTUs detected in at least one library; panel_dir is expected to hold the CheckV-filtered targets).
If panel_dir/species_map.tsv is present (columns: votu, species), also writes species-level
aggregates viral_species_long.tsv and viral_species_rpm.tsv (summing mutually exclusive primary
alignments across curated strains of the same virus species; viral_species_rpm.tsv works directly
with plot.R).
"""
import collections
import csv
import json
import os
import subprocess
import sys

MIN_ID, MIN_COVERED = 90, 0.75
samples_tsv, panel, out = sys.argv[1:]


def read_tsv(path):
    with open(path) as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if any(v and v.strip() for v in r.values())]


def fasta_ids(path):
    ids = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return set(ids)


samples = read_tsv(samples_tsv)
assert samples, f"no sample rows in {samples_tsv}"
meta = [c for c in samples[0] if c not in ("sample", "fastq_1", "fastq_2")]
rep = {r["ref"]: r for r in read_tsv(f"{panel}/virus_units.tsv") if r["is_representative"] == "1"}
cv = {r["contig_id"]: r for r in read_tsv(f"{panel}/quality_summary.tsv")}
fa_ids = fasta_ids(f"{panel}/panel.fa")
assert set(cv) == set(rep) == fa_ids, "panel.fa, virus_units.tsv and quality_summary.tsv name different vOTUs"
votus = sorted(rep)

bams = [f"{out}/map/{s['sample']}.bam" for s in samples]
for b in bams:
    assert os.path.exists(b), f"missing BAM {b}"

coverm = subprocess.run(["coverm", "contig", "-b", *bams, "--min-read-percent-identity", str(MIN_ID),
                         "--contig-end-exclusion", "0", "-m", "count", "covered_fraction",
                         "--output-format", "sparse", "-t", "4"],
                        capture_output=True, text=True, check=True).stdout
reads, covered = {}, {}
for r in csv.DictReader(coverm.splitlines(), delimiter="\t"):
    key = (r["Sample"], r["Contig"])
    reads[key], covered[key] = int(r["Read Count"]), float(r["Covered Fraction"])

totals = {}
flowcells = {}
for s in samples:
    sid = s["sample"]
    total = json.load(open(f"{out}/fastp/{sid}.json"))["summary"]["after_filtering"]["total_reads"]
    assert total > 0, f"zero post-fastp reads for {sid}"
    totals[sid] = total
    fl = s.get("flowcell_lane", "").strip()
    if not fl or fl == "NA":
        lane_file = f"{out}/fastp/{sid}.lane"
        if os.path.exists(lane_file):
            fl = open(lane_file).read().strip()
    flowcells[sid] = {x.split(":")[0] for x in fl.split(",") if x and x != "NA"}

counted = {}
for s in samples:
    sid = s["sample"]
    for u in votus:
        counted[sid, u] = reads[sid, u] if covered[sid, u] >= MIN_COVERED else 0

viral_sum = {s["sample"]: sum(counted[s["sample"], u] for u in votus) for s in samples}
rpm = {(s["sample"], u): counted[s["sample"], u] / totals[s["sample"]] * 1e6 for s in samples for u in votus}
rpm_nv = {}
for s in samples:
    sid = s["sample"]
    denom = totals[sid] - viral_sum[sid]
    assert denom >= 0, f"viral reads ({viral_sum[sid]}) exceed reads_total ({totals[sid]}) for {sid}"
    for u in votus:
        rpm_nv[sid, u] = f"{counted[sid, u] / denom * 1e6:.3f}" if denom > 0 else "NA"

by_unit = collections.defaultdict(list)
for (sid, u), v in rpm.items():
    if v > 0:
        by_unit[u].append((v, sid))
for vs in by_unit.values():
    vs.sort(reverse=True)


def highest_other(sid, u, same_flowcell):
    return next(((v, o) for v, o in by_unit[u] if o != sid and (not same_flowcell or flowcells[o] & flowcells[sid])),
                (0.0, ""))


os.makedirs(f"{out}/results", exist_ok=True)
with open(f"{out}/results/viral_long.tsv", "w") as f:
    f.write("\t".join(["sample", *meta, "votu", "display_name", "checkv_quality", "miuvig_quality",
                       "checkv_completeness", "reads_id90", "covered_fraction", "detected", "reads",
                       "reads_total", "rpm", "rpm_nonviral",
                       "max_rpm_same_flowcell", "max_same_flowcell_library", "pct_of_max_same_flowcell",
                       "max_rpm_any_library", "max_any_library", "pct_of_max_any"]) + "\n")
    for s in samples:
        sid = s["sample"]
        for u in votus:
            detected = covered[sid, u] >= MIN_COVERED
            r = rpm[sid, u]
            cols = []
            for m, mo in (highest_other(sid, u, True), highest_other(sid, u, False)):
                cols += [f"{m:.3f}", mo, f"{100 * r / m:.4f}" if m else "NA"]
            f.write("\t".join([sid, *(s[c] for c in meta), u, rep[u]["display_name"],
                               cv[u]["checkv_quality"], cv[u]["miuvig_quality"], cv[u]["completeness"],
                               str(reads[sid, u]), f"{covered[sid, u]:.4f}", str(int(detected)),
                               str(counted[sid, u]), str(totals[sid]), f"{r:.3f}", rpm_nv[sid, u],
                               *cols]) + "\n")

det_votus = [u for u in votus if any(rpm[s["sample"], u] > 0 for s in samples)]
with open(f"{out}/results/viral_rpm.tsv", "w") as f:
    f.write("\t".join(["sample", *meta, *(f"{rep[u]['display_name']} [{u}]" for u in det_votus)]) + "\n")
    for s in samples:
        f.write("\t".join([s["sample"], *(s[c] for c in meta), *(f"{rpm[s['sample'], u]:.3f}" for u in det_votus)]) + "\n")

sp_path = f"{panel}/species_map.tsv"
if os.path.exists(sp_path):
    sp_rows = read_tsv(sp_path)
    sp_map = {}
    sp_votus = collections.defaultdict(list)
    for r in sp_rows:
        u, sp = r["votu"].strip(), r["species"].strip()
        assert u and sp, f"empty votu or species in {sp_path}"
        assert u not in sp_map, f"duplicate votu {u} in {sp_path}"
        sp_map[u] = sp
        sp_votus[sp].append(u)
    assert set(sp_map) == set(votus), "species_map.tsv and panel vOTUs do not match"
    species_list = list(sp_votus)
    sp_rpm = {}
    with open(f"{out}/results/viral_species_long.tsv", "w") as f:
        f.write("\t".join(["sample", *meta, "species", "n_votus", "n_votus_detected",
                           "max_covered_fraction", "reads_id90", "reads", "reads_total",
                           "rpm", "rpm_nonviral"]) + "\n")
        for s in samples:
            sid = s["sample"]
            denom = totals[sid] - viral_sum[sid]
            for sp in species_list:
                us = sp_votus[sp]
                n_det = sum(1 for u in us if covered[sid, u] >= MIN_COVERED)
                max_cov = max(covered[sid, u] for u in us)
                raw_id90 = sum(reads[sid, u] for u in us)
                cnt = sum(counted[sid, u] for u in us)
                r_val = cnt / totals[sid] * 1e6
                r_nv = f"{cnt / denom * 1e6:.3f}" if denom > 0 else "NA"
                sp_rpm[sid, sp] = r_val
                f.write("\t".join([sid, *(s[c] for c in meta), sp, str(len(us)), str(n_det),
                                   f"{max_cov:.4f}", str(raw_id90), str(cnt), str(totals[sid]),
                                   f"{r_val:.3f}", r_nv]) + "\n")
    det_species = [sp for sp in species_list if any(sp_rpm[s["sample"], sp] > 0 for s in samples)]
    def sp_hdr(sp):
        n = len(sp_votus[sp])
        return f"{sp} [{n}_vOTU{'s' if n > 1 else ''}]"
    with open(f"{out}/results/viral_species_rpm.tsv", "w") as f:
        f.write("\t".join(["sample", *meta, *(sp_hdr(sp) for sp in det_species)]) + "\n")
        for s in samples:
            f.write("\t".join([s["sample"], *(s[c] for c in meta),
                               *(f"{sp_rpm[s['sample'], sp]:.3f}" for sp in det_species)]) + "\n")
    print(f"{len(votus)} panel vOTUs ({len(det_votus)} detected), "
          f"{len(species_list)} species ({len(det_species)} detected) -> {out}/results/")
else:
    print(f"{len(votus)} panel vOTUs, {len(det_votus)} detected in at least one library -> {out}/results/")
