#!/usr/bin/env python3
# MAGIC_POOLED_SUBSAMPLE_TEMPLATE
#
# POOLED_SUBSAMPLE: one seeded random subsample of a fixed number of reads, drawn from all lane
# files of one read of a library taken together: a simple random sample without replacement of
# the pooled reads. No pooled copy of the library is written. The lane files are read in their
# order, twice: once to count the records, once to write the chosen ones.
#
#   pool_reads        the records of all lane files together
#   subsampled_reads  min(--reads, pool_reads): every record when the pool holds no more records
#                     than asked for, and none (an empty FASTQ) when the pool is empty
#
# The chosen records are random.Random(seed).sample(range(pool_reads), reads), sorted, and are
# written in their order in the lanes. A file whose line count is not a multiple of four, a
# record whose first line does not start with '@' or whose third line does not start with '+',
# or a file that is not gzip-compressed stops the task.
#
# Options (task.ext.args): --reads N (at least 1) and --seed S (at least 0), both required.
#
# Outputs: <prefix>.fastq.gz (gzip level 1 with a fixed header time, so a repeat run writes the
# same bytes) and <prefix>.subsample.json (the records per lane and in total, the request, the
# number written and the seed). Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded. Elsewhere the code uses no dollar sign and no backslash.

import argparse
import gzip
import json
import platform
import random
import shlex
import sys
from pathlib import Path

ARGS = bytes.fromhex("${(task.ext.args ?: '').toString().bytes.encodeHex()}").decode("utf-8")
PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
LANES = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson([ reads ].flatten().collect { read -> read.toString() }).bytes.encodeHex()}").decode("utf-8"))
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

NL = chr(10)
NEWLINE = NL.encode("ascii")
QUOTE = chr(34)
CHUNK = 1 << 20


def fail(message):
    sys.stderr.write("POOLED_SUBSAMPLE input error: " + message + NL)
    sys.exit(1)


class OptionParser(argparse.ArgumentParser):
    def error(self, message):
        fail("ext.args: " + message)


def parse_options(text):
    parser = OptionParser(prog="POOLED_SUBSAMPLE", add_help=False, allow_abbrev=False)
    parser.add_argument("--reads", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    try:
        tokens = shlex.split(text)
    except ValueError as err:
        fail("ext.args cannot be parsed: " + str(err))
    opts = parser.parse_args(tokens)
    if opts.reads < 1:
        fail("--reads must be at least 1, got " + str(opts.reads))
    if opts.seed < 0:
        fail("--seed must be at least 0, got " + str(opts.seed))
    return opts


def open_lane(path):
    try:
        handle = gzip.open(path, "rb")
        handle.peek(1)
    except gzip.BadGzipFile:
        fail(Path(path).name + " is not gzip-compressed")
    except OSError as err:
        fail(Path(path).name + " cannot be read: " + str(err))
    return handle


def count_records(path):
    """Records of one lane file: its lines (a last line without a newline counts) over four."""
    lines = 0
    last = NEWLINE
    with open_lane(path) as handle:
        while True:
            try:
                chunk = handle.read(CHUNK)
            except (OSError, EOFError) as err:
                fail(Path(path).name + " cannot be read: " + str(err))
            if not chunk:
                break
            lines += chunk.count(NEWLINE)
            last = chunk[-1:]
    if last != NEWLINE:
        lines += 1
    if lines % 4:
        fail(Path(path).name + " has " + str(lines) + " lines, which is not four lines per record")
    return lines // 4


def write_chosen(paths, chosen, out):
    """Write the records whose index in the pooled order is in `chosen` (sorted); return the count."""
    written = 0
    index = 0
    for path in paths:
        if written == len(chosen):
            break
        with open_lane(path) as handle:
            while written < len(chosen):
                head = handle.readline()
                if not head:
                    break
                seq = handle.readline()
                plus = handle.readline()
                qual = handle.readline()
                if not head.startswith(b"@") or not plus.startswith(b"+") or not qual:
                    fail(Path(path).name + ": record " + str(index + 1) + " of the pooled reads is not a FASTQ record")
                if index == chosen[written]:
                    if not qual.endswith(NEWLINE):
                        qual += NEWLINE
                    out.write(head + seq + plus + qual)
                    written += 1
                index += 1
    return written


def main():
    opts = parse_options(ARGS)
    if not LANES:
        fail("no lane file was given")
    counts = [count_records(path) for path in LANES]
    pool = sum(counts)
    if pool <= opts.reads:
        chosen = list(range(pool))
    else:
        chosen = sorted(random.Random(opts.seed).sample(range(pool), opts.reads))

    with open(PREFIX + ".fastq.gz", "wb") as raw:
        # Level 1: the subsample is read once, by the next step; the default level 9 takes several
        # times longer than reading the lanes
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=1) as out:
            written = write_chosen(LANES, chosen, out)
    if written != len(chosen):
        fail("wrote " + str(written) + " of " + str(len(chosen)) + " chosen records; the files changed while they were read")

    summary = {
        "lanes": [{"file": Path(path).name, "reads": n} for path, n in zip(LANES, counts)],
        "pool_reads": pool,
        "requested_reads": opts.reads,
        "subsampled_reads": written,
        "seed": opts.seed,
    }
    Path(PREFIX + ".subsample.json").write_text(json.dumps(summary, indent=2) + NL, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(QUOTE + PROCESS_NAME + QUOTE + ":" + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("POOLED_SUBSAMPLE: " + str(written) + " of " + str(pool) + " reads from " + str(len(LANES)) + " lane file(s)" + NL)


if __name__ == "__main__":
    main()
