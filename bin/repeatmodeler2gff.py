#!/usr/bin/env python3

import re
import sys
import argparse

from gffpal.gff import GFFRecord, Strand
from gffpal.attributes import GFFAttributes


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
        "-s", "--source",
        default="RepeatModeler",
        type=str,
        help="The source to use.",
    )

    parser.add_argument(
        "-t", "--type",
        default="repeat_region",
        type=str,
        help="The type to use.",
    )

    parser.add_argument(
        "-o", "--outfile",
        default=sys.stdout,
        type=argparse.FileType('w'),
        help="Output fasta file path. Default stdout.",
    )

    return parser.parse_args(args)


def parse_block(handle, source, type_):

    note = []
    name = None
    species = []

    ids = []

    for line in handle:
        sline = line.strip()
        if line.startswith("//"):
            break

        if line.startswith("#=GF ID"):
            name = sline.split("ID", maxsplit=1)[-1].strip()

        elif line.startswith("#=GF DE"):
            note.append(sline.split("DE", maxsplit=1)[-1].strip())

        elif line.startswith("#=GF TP"):
            species.extend(
                sline.split("TP", maxsplit=1)[-1].strip().split(";")
            )

        elif not line.startswith("#"):
            if len(line) ==1:
                continue
            else:
                ids.append(line.split(maxsplit=1)[0])

    seen = set()

    out = []
    for id_ in ids:
        if id_ in seen:
            continue
        else:
            seen.add(id_)

        seqid, start, end, strand = id_to_loc(id_)

        if len(species) == 0:
            custom = {}
        else:
            custom = {"species": ":".join(species)}

        attributes = GFFAttributes(
            name=name,
            note=note,
            custom=custom,
        )

        record = GFFRecord(
            seqid=seqid,
            source=source,
            type=type_,
            start=start,
            end=end,
            score=None,
            strand=strand,
            attributes=attributes,
        )

        out.append(record)

    return out


# RepeatModeler seed-alignment member names:
#   RepeatModeler 1.x : "seqid:start-end", reverse strand as start > end
#   RepeatModeler 2.x : "seqid:start-end_+" / "seqid:start-end_-"
# The seqid may itself contain ':', so the location is matched at the end.
LOC_REGEX = re.compile(r"^(?P<seqid>.+):(?P<start>[0-9]+)-(?P<end>[0-9]+)(?:_(?P<strand>[+-]))?$")


def id_to_loc(string):
    match = LOC_REGEX.match(string)
    if match is None:
        raise ValueError(
            "Cannot parse RepeatModeler sequence name: {!r}".format(string)
        )

    seqid = match.group("seqid")
    start = int(match.group("start"))
    end = int(match.group("end"))
    lo, hi = min(start, end), max(start, end)

    if match.group("strand") is not None:
        is_minus = match.group("strand") == "-"
    else:
        is_minus = start > end

    if is_minus:
        return seqid, lo - 1, hi, Strand.MINUS
    else:
        return seqid, lo - 1, hi, Strand.PLUS


def main():
    args = cli(sys.argv[0], sys.argv[1:])

    block = parse_block(args.infile, args.source, args.type)
    while len(block) > 0:
        for record in block:
            print(record, file=args.outfile)

        block = parse_block(args.infile, args.source, args.type)
    return


if __name__ == "__main__":
    main()
