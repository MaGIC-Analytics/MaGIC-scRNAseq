#!/usr/bin/env python3
"""Reference preparation for magic-scrnaseq (Python standard library only).

Three subcommands, one per pipeline step:

  filter  Filter a GTF by gene and transcript biotype; write the filtered GTF and a table of
          what was kept and removed, per gene type.
  append  Append extra FASTA records (transgenes, reporters) to the genome FASTA and their
          GTF records, given or generated, to the filtered GTF; write the added gene IDs.
  genes   Write the gene table of the final GTF and the list of exogenous features.

Every check that fails exits with status 1 and one sentence on standard error that names
what is wrong.
"""
import argparse
import collections
import gzip
import json
import os
import sys

# --------------------------------------------------------------------------- the filter rule
# A transcript qualifies when the type of its gene and its own type are both in KEPT_TYPES and
# it carries none of REMOVED_TAGS. A gene is kept when at least one of its transcripts
# qualifies. Of a kept gene every record stays, except the transcripts that carry one of
# REMOVED_TAGS (with their exons and other records): readthrough transcripts span two genes
# and would make the reads of both multi-gene reads. The gene record of a kept gene that lost
# transcripts shrinks to the span of the records that remain; every other line is copied as
# it is.
KEPT_TYPES = (
    "protein_coding",
    "protein_coding_LoF",
    "lncRNA",
    "IG_C_gene",
    "IG_D_gene",
    "IG_J_gene",
    "IG_LV_gene",
    "IG_V_gene",
    "IG_V_pseudogene",
    "IG_J_pseudogene",
    "IG_C_pseudogene",
    "TR_C_gene",
    "TR_D_gene",
    "TR_J_gene",
    "TR_V_gene",
    "TR_V_pseudogene",
    "TR_J_pseudogene",
)
REMOVED_TAGS = ("readthrough_transcript", "PAR")

# Gene type of records generated for an extra FASTA record, and of extra GTF records that
# have none: a type every biotype filter keeps.
EXOGENOUS_GENE_TYPE = "protein_coding"
GENERATED_SOURCE = "exogenous"
ID_CHARACTERS = set("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-")
FASTA_WIDTH = 60


class InputError(Exception):
    """A problem with the input files, reported in one sentence."""


# ----------------------------------------------------------------------------- reading files
def open_text(path):
    """Open a text file that may be gzipped (recognised by its first two bytes)."""
    with open(path, "rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path)


def split_attributes(field):
    """Split a GTF attribute field at the semicolons that are not inside quotes."""
    parts = []
    current = []
    quoted = False
    for char in field:
        if char == '"':
            quoted = not quoted
        if char == ";" and not quoted:
            parts.append("".join(current))
            current = []
        else:
            current.append(char)
    parts.append("".join(current))
    return [part.strip() for part in parts if part.strip()]


def parse_attributes(field):
    """The attributes of a GTF record: a dict of first values, and the list of tags."""
    values = {}
    tags = []
    for part in split_attributes(field):
        key, _, value = part.partition(" ")
        value = value.strip()
        if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
            value = value[1:-1]
        if key == "tag":
            tags.append(value)
        elif key not in values:
            values[key] = value
    return values, tags


def gtf_records(path, label):
    """Yield (line number, line, fields, attributes, tags) for every record of a GTF."""
    with open_text(path) as handle:
        for number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise InputError(f"{label} line {number} has {len(fields)} tab-separated fields; a GTF record has 9")
            attrs, tags = parse_attributes(fields[8])
            if not attrs.get("gene_id"):
                raise InputError(f"{label} line {number} has no gene_id")
            yield number, line, fields, attrs, tags


def gene_type_of(attrs):
    return attrs.get("gene_type", attrs.get("gene_biotype"))


def transcript_type_of(attrs):
    return attrs.get("transcript_type", attrs.get("transcript_biotype"))


def unversioned(gene_id):
    """An Ensembl or GENCODE gene ID without its version (and without a _PAR_Y suffix).

    ENSG00000182378.14 and ENSG00000182378.14_PAR_Y both give ENSG00000182378; any other ID
    is returned as it is.
    """
    head, dot, tail = gene_id.partition(".")
    if dot and head.startswith("ENS") and len(head) >= 15 and head[-11:].isdigit() and tail[:1].isdigit():
        return head
    return gene_id


def read_id_list(path):
    """IDs of a list file, one per line; blank lines and lines starting with # are skipped."""
    ids = []
    with open_text(path) as handle:
        for line in handle:
            text = line.strip()
            if text and not text.startswith("#"):
                ids.append(text)
    return ids


def unique(items):
    return list(dict.fromkeys(items))


def listed(items, limit=10):
    items = list(items)
    text = ", ".join(items[:limit])
    return text + (f" and {len(items) - limit} more" if len(items) > limit else "")


# ---------------------------------------------------------------------------------- filter
def filter_decisions(path):
    """What the filter rule keeps of a GTF: the genes kept, the transcripts removed and the new
    span of each kept gene that lost transcripts. One pass over the GTF; nothing is written."""
    gene_line_type = {}
    record_gene_type = {}
    transcripts = {}
    other_spans = {}
    has_type = False
    for _number, _line, fields, attrs, tags in gtf_records(path, "--gtf"):
        gene_id = attrs["gene_id"]
        start, end = int(fields[3]), int(fields[4])
        gtype = gene_type_of(attrs)
        if gtype is not None:
            has_type = True
            record_gene_type.setdefault(gene_id, gtype)
            if fields[2] == "gene":
                gene_line_type[gene_id] = gtype
        else:
            record_gene_type.setdefault(gene_id, None)
        transcript_id = attrs.get("transcript_id")
        if transcript_id and fields[2] != "gene":
            entry = transcripts.setdefault(
                transcript_id, {"gene": gene_id, "type": None, "tags": set(), "gene_type": None, "start": start, "end": end}
            )
            entry["start"] = min(entry["start"], start)
            entry["end"] = max(entry["end"], end)
            if entry["gene"] != gene_id:
                raise InputError(f"--gtf: transcript {transcript_id} belongs to two genes, {entry['gene']} and {gene_id}")
            ttype = transcript_type_of(attrs)
            if ttype is not None and (entry["type"] is None or fields[2] == "transcript"):
                entry["type"] = ttype
            if gtype is not None and entry["gene_type"] is None:
                entry["gene_type"] = gtype
            entry["tags"].update(tags)
        elif fields[2] != "gene":
            span = other_spans.setdefault(gene_id, [start, end])
            span[0], span[1] = min(span[0], start), max(span[1], end)
    if not has_type:
        raise InputError(
            "--gtf has neither gene_type nor gene_biotype attributes, so it cannot be filtered by biotype; "
            "set --skip_gtf_filter to use it unfiltered"
        )

    def gene_type(gene_id):
        return gene_line_type.get(gene_id, record_gene_type.get(gene_id))

    kept_types = set(KEPT_TYPES)
    removed_tags = set(REMOVED_TAGS)
    kept_genes = set()
    for entry in transcripts.values():
        gtype = gene_type(entry["gene"]) or entry["gene_type"]
        ttype = entry["type"] or gtype
        if gtype in kept_types and ttype in kept_types and not (entry["tags"] & removed_tags):
            kept_genes.add(entry["gene"])
    removed_transcripts = {
        tid for tid, entry in transcripts.items() if entry["gene"] not in kept_genes or entry["tags"] & removed_tags
    }
    return {
        "genes": list(record_gene_type),
        "gene_type": gene_type,
        "transcripts": transcripts,
        "kept": kept_genes,
        "removed_transcripts": removed_transcripts,
        "spans": remaining_gene_spans(transcripts, removed_transcripts, kept_genes, other_spans),
    }


def filtered_records(path, decisions, shrunk=None):
    """The records of a GTF that the filter keeps, in input order, the gene record of a kept gene
    that lost transcripts shrunk to what remains (counted in shrunk[0] when given)."""
    for number, line, fields, attrs, tags in gtf_records(path, "--gtf"):
        gene_id = attrs["gene_id"]
        if gene_id not in decisions["kept"]:
            continue
        transcript_id = attrs.get("transcript_id")
        if transcript_id and fields[2] != "gene" and transcript_id in decisions["removed_transcripts"]:
            continue
        span = decisions["spans"].get(gene_id) if fields[2] == "gene" else None
        if span and (int(fields[3]), int(fields[4])) != span:
            fields[3], fields[4] = str(span[0]), str(span[1])
            line = "\t".join(fields) + "\n"
            if shrunk is not None:
                shrunk[0] += 1
        yield number, line, fields, attrs, tags


def run_filter(args):
    decisions = filter_decisions(args.gtf)
    shrunk = [0]
    with open(args.out, "w") as out:
        for _number, line, _fields, _attrs, _tags in filtered_records(args.gtf, decisions, shrunk):
            out.write(line if line.endswith("\n") else line + "\n")

    gene_type = decisions["gene_type"]
    kept_genes = decisions["kept"]
    removed_transcripts = decisions["removed_transcripts"]
    transcripts = decisions["transcripts"]
    rows = collections.OrderedDict()
    for gene_id in decisions["genes"]:
        row = rows.setdefault(gene_type(gene_id) or "", [0, 0, 0, 0])
        row[0] += 1
        row[1] += gene_id in kept_genes
    for tid, entry in transcripts.items():
        row = rows.setdefault(gene_type(entry["gene"]) or "", [0, 0, 0, 0])
        row[2] += 1
        row[3] += tid not in removed_transcripts
    with open(args.removed, "w") as out:
        out.write("gene_type\tgenes_in\tgenes_kept\tgenes_removed\ttranscripts_in\ttranscripts_kept\ttranscripts_removed\n")
        for gtype, (g_in, g_kept, t_in, t_kept) in sorted(rows.items(), key=lambda item: (-item[1][0], item[0])):
            out.write(f"{gtype}\t{g_in}\t{g_kept}\t{g_in - g_kept}\t{t_in}\t{t_kept}\t{t_in - t_kept}\n")
    print(
        f"GTF filter: {len(kept_genes)} of {len(decisions['genes'])} genes kept, "
        f"{len(transcripts) - len(removed_transcripts)} of {len(transcripts)} transcripts kept, "
        f"{shrunk[0]} gene record(s) shrunk to their remaining transcripts"
    )


def remaining_gene_spans(transcripts, removed_transcripts, kept_genes, other_spans):
    """The span of what remains of each kept gene that lost transcripts: start and end over its
    remaining transcripts and its other records that are not the gene record."""
    affected = {entry["gene"] for tid, entry in transcripts.items() if tid in removed_transcripts} & kept_genes
    spans = {}
    for tid, entry in transcripts.items():
        if entry["gene"] in affected and tid not in removed_transcripts:
            span = spans.setdefault(entry["gene"], [entry["start"], entry["end"]])
            span[0], span[1] = min(span[0], entry["start"]), max(span[1], entry["end"])
    for gene_id, (start, end) in other_spans.items():
        if gene_id in spans:
            spans[gene_id] = [min(spans[gene_id][0], start), max(spans[gene_id][1], end)]
    return {gene_id: (span[0], span[1]) for gene_id, span in spans.items()}


# ---------------------------------------------------------------------------------- append
def read_fasta_records(path, label):
    """The records of a FASTA file as an ordered dict of ID to list of sequence lines."""
    records = collections.OrderedDict()
    current = None
    with open_text(path) as handle:
        for line in handle:
            text = line.strip()
            if not text:
                continue
            if text.startswith(">"):
                words = text[1:].split()
                record_id = words[0] if words else ""
                if not record_id or not set(record_id) <= ID_CHARACTERS:
                    raise InputError(
                        f"{label}: record name '{record_id}' is not allowed; use letters, digits, '_', '.' and '-' only"
                    )
                if record_id in records:
                    raise InputError(f"{label}: record {record_id} appears twice")
                records[record_id] = []
                current = record_id
            else:
                if current is None:
                    raise InputError(f"{label}: sequence before the first record name")
                records[current].append(text)
    for record_id, lines in records.items():
        if not "".join(lines):
            raise InputError(f"{label}: record {record_id} has no sequence")
    if not records:
        raise InputError(f"{label} holds no record")
    return records


def attribute_text(pairs):
    return " ".join(f'{key} "{value}";' for key, value in pairs)


def generated_records(contig, length):
    """One full-length gene, transcript and exon record for an extra FASTA record."""
    transcript_id = f"{contig}-T1"
    gene = [("gene_id", contig), ("gene_name", contig), ("gene_type", EXOGENOUS_GENE_TYPE)]
    transcript = [
        ("gene_id", contig),
        ("transcript_id", transcript_id),
        ("gene_type", EXOGENOUS_GENE_TYPE),
        ("gene_name", contig),
        ("transcript_type", EXOGENOUS_GENE_TYPE),
        ("transcript_name", transcript_id),
    ]
    prefix = f"{contig}\t{GENERATED_SOURCE}\t"
    middle = f"\t1\t{length}\t.\t+\t.\t"
    return [
        prefix + "gene" + middle + attribute_text(gene),
        prefix + "transcript" + middle + attribute_text(transcript),
        prefix + "exon" + middle + attribute_text(transcript) + " exon_number 1;",
    ]


def run_append(args):
    extra = read_fasta_records(args.extra_fasta, "--extra_fasta") if args.extra_fasta else collections.OrderedDict()
    lengths = {record_id: len("".join(lines)) for record_id, lines in extra.items()}

    host_contigs = set()
    with open(args.out_fasta, "w") as out:
        with open_text(args.fasta) as handle:
            for line in handle:
                if line.startswith(">"):
                    words = line[1:].split()
                    host_contigs.add(words[0] if words else "")
                out.write(line if line.endswith("\n") else line + "\n")
        clash = [record_id for record_id in extra if record_id in host_contigs]
        if clash:
            raise InputError(f"--extra_fasta: contig name(s) {listed(clash)} already exist in the genome FASTA")
        for record_id, lines in extra.items():
            sequence = "".join(lines)
            out.write(f">{record_id}\n")
            for start in range(0, len(sequence), FASTA_WIDTH):
                out.write(sequence[start : start + FASTA_WIDTH] + "\n")

    host_ids = set()
    with open(args.out_gtf, "w") as out:
        for _number, line, _fields, attrs, _tags in gtf_records(args.gtf, "--gtf"):
            host_ids.add(attrs["gene_id"])
            host_ids.add(unversioned(attrs["gene_id"]))
            out.write(line if line.endswith("\n") else line + "\n")

        added = []
        notes = []
        covered = set()
        if args.extra_gtf:
            filled = {}
            for number, line, fields, attrs, _tags in gtf_records(args.extra_gtf, "--extra_gtf"):
                where = f"--extra_gtf line {number}"
                contig = fields[0]
                if contig not in extra:
                    raise InputError(f"{where}: contig {contig} is not a record of --extra_fasta")
                try:
                    start, end = int(fields[3]), int(fields[4])
                except ValueError:
                    raise InputError(f"{where}: start and end must be whole numbers")
                if not 1 <= start <= end <= lengths[contig]:
                    raise InputError(
                        f"{where}: {start}-{end} does not lie within contig {contig} (length {lengths[contig]})"
                    )
                gene_id = attrs["gene_id"]
                if fields[2] != "gene" and not attrs.get("transcript_id"):
                    raise InputError(f"{where}: the {fields[2]} record has no transcript_id, which every record but a gene needs")
                fills = []
                if not attrs.get("gene_name"):
                    fills.append(("gene_name", gene_id))
                if not gene_type_of(attrs):
                    fills.append(("gene_type", EXOGENOUS_GENE_TYPE))
                for key, value in fills:
                    if (gene_id, key) not in filled:
                        filled[(gene_id, key)] = value
                        notes.append(f"--extra_gtf: gene {gene_id} has no {key}; {key} \"{value}\" was added to its records")
                text = fields[8].rstrip()
                if fills:
                    text = (text if text.endswith(";") else text + ";") + " " + attribute_text(fills)
                fields[8] = text
                out.write("\t".join(fields) + "\n")
                covered.add(contig)
                added.append(gene_id)
        for contig in extra:
            if contig in covered:
                continue
            if args.extra_gtf:
                notes.append(f"--extra_gtf has no record on contig {contig}; one gene {contig} spanning the contig was generated")
            for line in generated_records(contig, lengths[contig]):
                out.write(line + "\n")
            added.append(contig)

    added = unique(added)
    clash = [gene_id for gene_id in added if gene_id in host_ids or unversioned(gene_id) in host_ids]
    if clash:
        raise InputError(f"gene ID(s) {listed(clash)} of the extra records already exist in --gtf")
    with open(args.added, "w") as out:
        out.write("".join(f"{gene_id}\n" for gene_id in added))
    with open(args.notes, "w") as out:
        out.write("".join(f"{note}\n" for note in notes))
    for note in notes:
        print(note)
    print(f"Appended {len(extra)} FASTA record(s) and {len(added)} gene(s)")


# ----------------------------------------------------------------------------------- genes
# A given STAR index is compared with the gene table by gene ID (without version), in one of
# two ways:
#   cut   the table serves the STAR index alone: genes of the table that the index lacks are
#         left out, with one information line giving their count;
#   warn  the table serves Cell Ranger as well: it stays whole, and genes that the index lacks
#         give a warning (the two aligners then count different genes).
# Either way, genes of the index that the GTF lacks stop the run (their counts would have no
# name or position), and so do genes of the index that the GTF has but the biotype filter
# removes, when the filter was applied in memory (an index built from an unfiltered GTF).
def compare_with_star_index(table_ids, gtf_ids, gene_info_path, mode):
    """(error, ids to keep or None, note) of the comparison with a STAR index's geneInfo.tab.
    table_ids: the table's genes after any in-memory filter; gtf_ids: every gene of the GTF."""
    with open_text(gene_info_path) as handle:
        lines = [line.rstrip("\n") for line in handle if line.strip()]
    index_ids = unique(unversioned(line.split("\t")[0]) for line in lines[1:])
    table_set = set(table_ids)
    gtf_set = set(gtf_ids)
    index_set = set(index_ids)
    unfiltered = [gene_id for gene_id in index_ids if gene_id in gtf_set and gene_id not in table_set]
    if unfiltered:
        return (
            f"the STAR index contains {len(unfiltered)} gene(s) of unfiltered biotypes ({listed(unfiltered)}): "
            "pass a STARsolo index built from the filtered GTF, or set --skip_gtf_filter to use this one",
            None, None,
        )
    only_index = [gene_id for gene_id in index_ids if gene_id not in table_set]
    if only_index:
        return (
            f"the STAR index holds {len(only_index)} gene(s) that the gene table lacks ({listed(only_index)}): "
            "give the GTF the index was built from, or build the index from this GTF",
            None, None,
        )
    only_table = [gene_id for gene_id in table_ids if gene_id not in index_set]
    if not only_table:
        return None, None, None
    if mode == "cut":
        return None, index_set, (
            "info",
            f"{len(only_table)} gene(s) of the GTF that the STAR index does not hold are left out of genes.tsv",
        )
    return None, None, (
        "warning",
        f"the gene table holds {len(only_table)} gene(s) that the STAR index lacks; "
        "they are in genes.tsv but STARsolo does not count them",
    )


def reference_gtf(path):
    """The GTF of the gene table: the file given, or the genes/genes.gtf.gz or genes/genes.gtf of
    a Cell Ranger reference folder."""
    if not os.path.isdir(path):
        return path
    for relative in ("genes/genes.gtf.gz", "genes/genes.gtf"):
        candidate = os.path.join(path, relative)
        if os.path.isfile(candidate):
            return candidate
    raise InputError(
        f"the Cell Ranger reference '{os.path.basename(os.path.normpath(path))}' has no genes/genes.gtf.gz or "
        "genes/genes.gtf, from which the gene table is built"
    )


def run_genes(args):
    args.gtf = reference_gtf(args.gtf)
    gtf_ids = None
    records = gtf_records(args.gtf, "--gtf")
    if args.filter_in_memory:
        decisions = filter_decisions(args.gtf)
        gtf_ids = [unversioned(gene_id) for gene_id in decisions["genes"]]
        records = filtered_records(args.gtf, decisions)
    genes = collections.OrderedDict()
    for number, _line, fields, attrs, _tags in records:
        gene_id = attrs["gene_id"]
        start, end = int(fields[3]), int(fields[4])
        entry = genes.get(gene_id)
        if entry is None:
            entry = genes[gene_id] = {
                "contig": fields[0], "strand": fields[6], "start": start, "end": end,
                "name": None, "type": None, "from_gene_line": False,
            }
        elif (entry["contig"], entry["strand"]) != (fields[0], fields[6]):
            raise InputError(
                f"--gtf line {number}: gene {gene_id} has records on {entry['contig']} {entry['strand']} "
                f"and {fields[0]} {fields[6]}; a gene lies on one contig and one strand"
            )
        if fields[2] == "gene":
            entry.update(start=start, end=end, from_gene_line=True)
            entry["name"] = attrs.get("gene_name") or entry["name"]
            entry["type"] = gene_type_of(attrs) or entry["type"]
        else:
            if not entry["from_gene_line"]:
                entry["start"] = min(entry["start"], start)
                entry["end"] = max(entry["end"], end)
            entry["name"] = entry["name"] or attrs.get("gene_name")
            entry["type"] = entry["type"] or gene_type_of(attrs)

    by_unversioned = collections.OrderedDict()
    for gene_id in genes:
        by_unversioned.setdefault(unversioned(gene_id), []).append(gene_id)
    repeated = {key: ids for key, ids in by_unversioned.items() if len(ids) > 1}
    if repeated:
        examples = [f"{key} ({', '.join(ids)})" for key, ids in repeated.items()]
        raise InputError(
            f"the gene ID without its version is not unique for {len(repeated)} gene(s): {listed(examples, 5)}. "
            "Older GENCODE releases give the copies of the genes in the chrY pseudo-autosomal regions the ID of the "
            "chrX copy with the suffix _PAR_Y; use a GTF without them (GENCODE 44 or later, or with those records removed)"
        )

    notes = []
    cut_away = set()
    if args.star_gene_info:
        table_ids = [unversioned(gene_id) for gene_id in genes]
        error, keep, note = compare_with_star_index(
            table_ids, gtf_ids if gtf_ids is not None else table_ids, args.star_gene_info, args.star_comparison
        )
        if error:
            raise InputError(error)
        if keep is not None:
            cut_away = {gene_id for gene_id in genes if unversioned(gene_id) not in keep}
            genes = collections.OrderedDict((gene_id, entry) for gene_id, entry in genes.items() if gene_id not in cut_away)
        if note:
            notes.append(note)

    exogenous = []
    if args.added:
        exogenous.extend(read_id_list(args.added))
    if args.exogenous:
        exogenous.extend(read_id_list(args.exogenous))
    known = {}
    for gene_id in genes:
        known[gene_id] = unversioned(gene_id)
        known[unversioned(gene_id)] = unversioned(gene_id)
    cut_known = {key for gene_id in cut_away for key in (gene_id, unversioned(gene_id))}
    not_held = [feature for feature in exogenous if feature not in known and feature in cut_known]
    if not_held:
        raise InputError(
            f"exogenous feature(s) {listed(not_held)} are genes of the GTF that the STAR index does not hold, "
            "so they are not in the gene table"
        )
    missing = [feature for feature in exogenous if feature not in known]
    if missing:
        raise InputError(f"exogenous feature(s) {listed(missing)} are not genes of the final GTF")
    exogenous_ids = unique(known[feature] for feature in exogenous)
    exogenous_set = set(exogenous_ids)

    symbols = collections.Counter()
    without_name = 0
    with open(args.out, "w") as out:
        out.write("gene_id_versioned\tgene_id\tgene_symbol\tgene_type\tchromosome\tstart\tend\tstrand\tis_exogenous\n")
        for gene_id, entry in genes.items():
            plain = unversioned(gene_id)
            symbol = entry["name"] or plain
            without_name += not entry["name"]
            symbols[symbol] += 1
            flag = "true" if plain in exogenous_set else "false"
            out.write(
                f"{gene_id}\t{plain}\t{symbol}\t{entry['type'] or ''}\t{entry['contig']}\t"
                f"{entry['start']}\t{entry['end']}\t{entry['strand']}\t{flag}\n"
            )
    with open(args.exogenous_out, "w") as out:
        out.write("".join(f"{feature}\n" for feature in exogenous_ids))
    shared = {symbol: count for symbol, count in symbols.items() if count > 1}
    summary = collections.OrderedDict(
        genes=len(genes),
        exogenous_features=len(exogenous_ids),
        genes_without_gene_name=without_name,
        symbols_shared_by_several_genes=len(shared),
        genes_with_a_shared_symbol=sum(shared.values()),
    )
    with open(args.summary, "w") as out:
        json.dump(summary, out, indent=2)
        out.write("\n")
    with open(args.notes, "w") as out:
        out.write("".join(f"{kind}: {text}\n" for kind, text in notes))
    for kind, text in notes:
        print(f"{kind}: {text}")
    print(json.dumps(summary))


# ------------------------------------------------------------------------------------ main
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    p_filter = commands.add_parser("filter", help="filter a GTF by biotype")
    p_filter.add_argument("--gtf", required=True, help="GTF, may be gzipped")
    p_filter.add_argument("--out", required=True, help="filtered GTF")
    p_filter.add_argument("--removed", required=True, help="table of genes and transcripts kept and removed per gene type")

    p_append = commands.add_parser("append", help="append extra FASTA and GTF records")
    p_append.add_argument("--fasta", required=True, help="genome FASTA, may be gzipped")
    p_append.add_argument("--gtf", required=True, help="filtered GTF, may be gzipped")
    p_append.add_argument("--extra-fasta", help="extra FASTA records, may be gzipped")
    p_append.add_argument("--extra-gtf", help="GTF records of the extra FASTA records, may be gzipped")
    p_append.add_argument("--out-fasta", required=True)
    p_append.add_argument("--out-gtf", required=True)
    p_append.add_argument("--added", required=True, help="gene IDs of the appended records, one per line")
    p_append.add_argument("--notes", required=True, help="one line per attribute filled in or gene generated")

    p_genes = commands.add_parser("genes", help="write the gene table")
    p_genes.add_argument("--gtf", required=True, help="final GTF, may be gzipped, or a Cell Ranger reference folder (its genes/genes.gtf(.gz))")
    p_genes.add_argument("--added", help="gene IDs of appended records, one per line")
    p_genes.add_argument("--exogenous", help="further exogenous feature IDs, one per line")
    p_genes.add_argument("--out", required=True, help="gene table")
    p_genes.add_argument("--exogenous-out", required=True, help="exogenous feature IDs without version, one per line")
    p_genes.add_argument("--summary", required=True, help="JSON summary of the gene table")
    p_genes.add_argument("--star-gene-info", help="geneInfo.tab of a given STAR index, compared with the table")
    p_genes.add_argument(
        "--star-comparison", choices=["cut", "warn"], default="warn",
        help="cut: leave out genes the STAR index lacks (the table serves it alone); warn: keep them with a warning",
    )
    p_genes.add_argument(
        "--filter-in-memory", action="store_true",
        help="apply the biotype filter and the shrinking of gene records to --gtf while reading it",
    )
    p_genes.add_argument(
        "--notes", required=True,
        help="one line per note of the comparison with the STAR index, starting with 'info: ' or 'warning: '",
    )

    args = parser.parse_args(argv)
    try:
        {"filter": run_filter, "append": run_append, "genes": run_genes}[args.command](args)
    except InputError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
