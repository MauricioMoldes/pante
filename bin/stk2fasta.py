#!/usr/bin/env python3

import re
import sys
import argparse

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def cli(prog, args):
    parser = argparse.ArgumentParser(
        prog=prog,
        description=""" Extracts all sequences from a stockholm msa file into a
        single fasta without gaps.
        """
    )

    parser.add_argument(
        "infile",
        default=sys.stdin,
        type=argparse.FileType('r'),
        help="Input stockholm files. Use '-' for stdin.",
    )

    parser.add_argument(
        "-o", "--outfile",
        default=sys.stdout,
        type=argparse.FileType('w'),
        help="Output fasta file path. Default stdout.",
    )

    return parser.parse_args(args)


# RepeatModeler 2.x names members "seqid:start-end_+" / "_-". Downstream
# scripts (exclude_contained_subseqs.py, filter_clusters.py) expect the
# RepeatModeler 1.x form "seqid:start-end", with the reverse strand written
# as start > end, so 2.x names are converted to that.
STRANDED_LOC = re.compile(r"^(?P<seqid>.+):(?P<start>[0-9]+)-(?P<end>[0-9]+)_(?P<strand>[+-])$")


def normalise_id(id_):
    match = STRANDED_LOC.match(id_)
    if match is None:
        return id_

    start = int(match.group("start"))
    end = int(match.group("end"))
    lo, hi = min(start, end), max(start, end)

    if match.group("strand") == "-":
        return "{}:{}-{}".format(match.group("seqid"), hi, lo)
    else:
        return "{}:{}-{}".format(match.group("seqid"), lo, hi)


def line_to_seq(line, regex):
    sline = regex.split(line.strip(), maxsplit=1)
    id_ = normalise_id(sline[0])
    seq = SeqRecord(
        id=id_,
        name=id_,
        description=id_,
        seq=Seq(sline[1].replace("-", "").replace(".", "")),
    )

    return seq


def main():
    args = cli(sys.argv[0], sys.argv[1:])
    regex = re.compile(r"\s+")

    seen = set()
    seqs = []
    for line in args.infile:
        if line.startswith("#") or line.startswith("/") or len(line) == 1:
            continue

        seq = line_to_seq(line, regex)
        if seq.id not in seen:
            seqs.append(seq)

        seen.add(seq.id)

    SeqIO.write(seqs, args.outfile, "fasta")
    return


if __name__ == "__main__":
    main()
