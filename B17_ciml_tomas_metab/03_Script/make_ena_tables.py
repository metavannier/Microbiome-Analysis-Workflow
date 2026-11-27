#!/usr/bin/env python3
# #################################################################
#
#   Tables for the submission of the raw reads to the European
#   Nucleotide Archive (ENA, Webin Portal):
#
#   - ena_samples.tsv: one row per sample, columns named as the fields
#     of the checklist "GSC MIxS host associated" (ERC000013), to copy
#     into the sample spreadsheet downloaded from the Webin Portal;
#   - ena_reads.tsv: one row per sample (paired FASTQ files with their
#     MD5 checksums), columns of the Webin "paired reads, two FASTQ
#     files" read spreadsheet.
#
#   Usage (from the project directory, raw reads in 00_RowData):
#       python3 03_Script/make_ena_tables.py --study PRJEBxxxxx \
#           --latitude 43.23 --longitude 5.44 \
#           --sample-template Checklist_GSC-MIxS_host_associated.tsv \
#           --read-template <read template downloaded from Webin>.tsv
#
#   With --sample-template / --read-template (the .tsv files downloaded
#   from the Webin Portal, NOT re-saved with Excel), the templates are
#   filled directly: their first lines ("Checklist ...", field names,
#   "#units") are kept and every column is filled by name. Upload the
#   *_webin.tsv files as they are (tab-separated, no BOM).
#
#   Check every value before the submission (collection dates, location,
#   diet description, project name): see the WARNING lines.
#
# #################################################################

import argparse
import csv
import datetime
import glob
import hashlib
import os
import re
import sys

# Body-site of sample-metadata.tsv -> (host body site and local
# environmental context [UBERON], environmental medium [ENVO], label).
# No ontology term exists for the caecal content: free text.
BODY_SITE = {
    "Feces": ("colon [UBERON:0001155]", "fecal material [ENVO:00002003]",
              "feces"),
    "Caecum": ("caecum [UBERON:0001153]", "caecal content", "caecal content"),
    "Ileal": ("ileum [UBERON:0002116]", "chyme material [ENVO:02000026]",
              "ileal content"),
}
BROAD_SCALE = "laboratory environment [ENVO:01001405]"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_lines(path):
    """Lines of a template, without BOM, carriage returns and the empty
    cells that a spreadsheet program appends at the end of a line, and
    the line ending of the template."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        text = fh.read()
    eol = "\r\n" if "\r\n" in text else "\n"
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    return [line.rstrip("\t") for line in text.split("\n") if line.strip()], eol


def fill_template(template, records, key, out_path, warnings):
    """Fill a Webin template: lines before the field-name line (e.g.
    'Checklist<TAB>ERC000013<TAB>...') and the '#...' lines after it (e.g.
    '#units') are kept; one row per record, columns matched by name."""
    lines, eol = read_lines(template)
    try:
        h = next(i for i, line in enumerate(lines)
                 if key in [c.strip().strip('"') for c in line.split("\t")])
    except StopIteration:
        sys.exit(f"ERROR: no '{key}' column in {template}")
    header = [c.strip().strip('"') for c in lines[h].split("\t")]
    body = h + 1
    while body < len(lines) and lines[body].startswith("#"):
        body += 1
    if body < len(lines):
        warnings.append(f"{template}: {len(lines) - body} existing data rows "
                        "ignored (only the template header is kept)")
    unused = sorted(set(records[0]) - set(header)) if records else []
    if unused:
        warnings.append(f"{template}: columns not in the template, not "
                        f"written (tick them in the Webin Portal if wanted): "
                        f"{', '.join(unused)}")
    empty = [c for c in header if c and records and c not in records[0]]
    if empty:
        warnings.append(f"{template}: template columns left empty: "
                        f"{', '.join(empty)}")
    with open(out_path, "w", encoding="ascii", errors="replace",
              newline="") as out:
        for line in lines[:h + 1]:
            out.write(line + eol)
        for line in lines[h + 1:body]:  # '#units' etc.: one cell per column
            cells = line.split("\t")
            cells += [""] * (len(header) - len(cells))
            out.write("\t".join(cells) + eol)
        for rec in records:
            out.write("\t".join(str(rec.get(c, "")) for c in header) + eol)
    print(f"{out_path}: {len(records)} rows (template {template})")


def read_accessions(path, sample_ids):
    """Sample alias -> accession from a Webin 'Samples report' export
    (CSV or TSV, any column order): in each row, a cell equal to a sample
    ID of the metadata and a cell ERS.../SAMEA... ."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        text = fh.read()
    delim = "\t" if text.count("\t") > text.count(",") else ","
    acc = {}
    for row in csv.reader(text.splitlines(), delimiter=delim):
        cells = [c.strip().strip('"') for c in row]
        alias = next((c for c in cells if c in sample_ids), None)
        ers = next((c for c in cells if re.fullmatch(r"ERS\d+", c)), None)
        sam = next((c for c in cells if re.fullmatch(r"SAM[END][AG]?\d+", c)), None)
        if alias and (ers or sam):
            acc[alias] = ers or sam
    return acc


def collection_date(name, fixes):
    """DDMMYY at the end of Name-sample (M2CTL-0-281117_Feces) -> ISO;
    fixes: {'040411': '040418'} corrects a wrong date in the names."""
    m = re.search(r"-(\d{6})_", name)
    if not m:
        return "not provided", "no date in the sample name"
    token = fixes.get(m.group(1), m.group(1))
    day, month, year = int(token[:2]), int(token[2:4]), int(token[4:])
    try:
        date = datetime.date(2000 + year, month, day).isoformat()
    except ValueError:
        return "not provided", f"invalid date in {name}"
    note = f"year 20{year:02d} in {name}" if year < 15 else ""
    return date, note


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", default="sample-metadata.tsv")
    p.add_argument("--raw-dir", default="00_RowData")
    p.add_argument("--r1-suffix", default="_R1_001.fastq.gz")
    p.add_argument("--r2-suffix", default="_R2_001.fastq.gz")
    p.add_argument("--study", default="",
                   help="study accession (PRJEB...) or alias registered "
                        "in the Webin Portal")
    p.add_argument("--project-name", default="Undernutrition mouse gut microbiota")
    p.add_argument("--country", default="France")
    p.add_argument("--latitude", default="not provided")
    p.add_argument("--longitude", default="not provided")
    p.add_argument("--diet", action="append", default=[],
                   metavar="CODE=DESCRIPTION",
                   help="host diet description, e.g. "
                        "'SAM=undernutrition diet (SAM)'; repeatable")
    p.add_argument("--fix-date", action="append", default=[],
                   metavar="DDMMYY=DDMMYY",
                   help="correct a date of the sample names, e.g. "
                        "040411=040418; repeatable")
    p.add_argument("--sample-accessions",
                   help="'Samples report' exported from the Webin Portal: "
                        "the reads then refer to the samples by accession "
                        "(ERS.../SAMEA...) instead of alias")
    p.add_argument("--sample-template",
                   help="sample spreadsheet downloaded from the Webin Portal "
                        "(checklist GSC MIxS host associated, ERC000013)")
    p.add_argument("--read-template",
                   help="read spreadsheet downloaded from the Webin Portal "
                        "(paired reads, two FASTQ files)")
    p.add_argument("--no-md5", action="store_true",
                   help="do not compute the MD5 checksums (quick test)")
    p.add_argument("--outdir", default=".")
    args = p.parse_args(argv)

    diets = dict(d.split("=", 1) for d in args.diet)
    fixes = dict(f.split("=", 1) for f in args.fix_date)
    bad = [f for f in fixes.items() if not all(re.fullmatch(r"\d{6}", x) for x in f)]
    if bad:
        sys.exit(f"ERROR: --fix-date expects DDMMYY=DDMMYY, got {bad}")
    with open(args.metadata, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["sample-id"].strip() and not r["sample-id"].startswith("#")]

    samples, reads, warnings = [], [], []
    accessions = {}
    if args.sample_accessions:
        accessions = read_accessions(args.sample_accessions,
                                     {r["sample-id"].strip() for r in rows})
        missing = [r["sample-id"].strip() for r in rows
                   if r["sample-id"].strip() not in accessions]
        print(f"{args.sample_accessions}: accessions of {len(accessions)} "
              f"samples")
        if missing:
            warnings.append(f"no accession in {args.sample_accessions} for "
                            f"{len(missing)} samples (alias kept): "
                            + ", ".join(missing))
    for r in rows:
        sid = r["sample-id"].strip()
        site, medium, label = BODY_SITE.get(
            r["Body-site"], (r["Body-site"], r["Body-site"], r["Body-site"]))
        date, note = collection_date(r["Name-sample"], fixes)
        if note:
            warnings.append(f"{sid}: collection date {date} ({note}): check it")
        diet = diets.get(r["Diet"], f"{r['Diet']} diet")
        samples.append({
            "sample_alias": sid,
            "tax_id": "410661",
            "scientific_name": "mouse gut metagenome",
            "sample_title": f"{r['Sexe']} mouse, {r['Diet']} diet, "
                            f"{label} ({sid})",
            "sample_description": f"{r['Name-sample']}; 16S rRNA gene V3-V4 "
                                  f"amplicon of the {label}",
            "project name": args.project_name,
            "collection date": date,
            "geographic location (country and/or sea)": args.country,
            "geographic location (latitude)": args.latitude,
            "geographic location (longitude)": args.longitude,
            "broad-scale environmental context": BROAD_SCALE,
            "local environmental context": site,
            "environmental medium": medium,
            "host scientific name": "Mus musculus",
            "host taxid": "10090",
            "host sex": r["Sexe"].lower(),
            "host body site": site,
            "host diet": diet,
            "target gene": "16S rRNA",
            "target subfragment": "V3-V4",
            "pcr primers": "FWD:CCTACGGGNGGCWGCAG;REV:GACTACHVGGGTATCTAATCC",
            "pcr conditions": "45 cycles, KAPA HiFi HotStart ReadyMix",
        })

        r1 = glob.glob(os.path.join(args.raw_dir, f"{sid}_*{args.r1_suffix}"))
        r2 = glob.glob(os.path.join(args.raw_dir, f"{sid}_*{args.r2_suffix}"))
        if len(r1) != 1 or len(r2) != 1:
            warnings.append(f"{sid}: expected one R1 and one R2 file in "
                            f"{args.raw_dir}, found {len(r1)} and {len(r2)}")
            continue
        reads.append({
            "sample": accessions.get(sid, sid),
            "study": args.study,
            "instrument_model": "Illumina MiSeq",
            "library_name": sid,
            "library_source": "METAGENOMIC",
            "library_selection": "PCR",
            "library_strategy": "AMPLICON",
            "library_layout": "PAIRED",
            "design_description": "16S rRNA gene V3-V4 amplicon (341F/785R) "
                                  "of two DNA extractions pooled per sample, "
                                  "Illumina 16S Metagenomic Sequencing Library "
                                  "Preparation, MiSeq 2x250 bp",
            "library_construction_protocol": "PCR 45 cycles with KAPA HiFi "
                                             "HotStart ReadyMix and 341F/785R "
                                             "primers with Illumina overhang "
                                             "adapters, AMPure purification, "
                                             "dual-index PCR",
            "insert_size": "465",
            "forward_file_name": os.path.basename(r1[0]),
            "forward_file_md5": "" if args.no_md5 else md5(r1[0]),
            "reverse_file_name": os.path.basename(r2[0]),
            "reverse_file_md5": "" if args.no_md5 else md5(r2[0]),
        })

    os.makedirs(args.outdir, exist_ok=True)
    for name, table in (("ena_samples.tsv", samples), ("ena_reads.tsv", reads)):
        path = os.path.join(args.outdir, name)
        with open(path, "w", newline="") as out:
            if table:
                writer = csv.DictWriter(out, fieldnames=list(table[0]),
                                        delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(table)
        print(f"{path}: {len(table)} rows")
    if args.sample_template and samples:
        fill_template(args.sample_template, samples, "sample_alias",
                      os.path.join(args.outdir, "ena_samples_webin.tsv"),
                      warnings)
    if args.read_template and reads:
        fill_template(args.read_template, reads, "forward_file_name",
                      os.path.join(args.outdir, "ena_reads_webin.tsv"),
                      warnings)
    if not args.study:
        warnings.append("no --study: fill the 'study' column of ena_reads.tsv")
    if "not provided" in (args.latitude, args.longitude):
        warnings.append("latitude/longitude 'not provided': give the "
                        "coordinates of the animal facility if possible")
    for w in warnings:
        print("WARNING:", w, file=sys.stderr)


if __name__ == "__main__":
    main()
