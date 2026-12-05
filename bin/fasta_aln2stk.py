#!/usr/bin/env python3

import sys
import argparse
import os

from Bio import AlignIO


def cli(prog, args):
    parser = argparse.ArgumentParser(
        prog=prog,
        description=""" Extracts all sequences from a fasta msa file into a
        stockholm alignment file.
        """
    )

    parser.add_argument(
        "infiles",
        nargs="+",
        help="Input fasta MSA files, or directories containing them.",
    )

    parser.add_argument(
        "-o", "--outfile",
        default=sys.stdout,
        type=argparse.FileType('w'),
        help="Output stockholm file. Default stdout.",
    )

    return parser.parse_args(args)


def expand_paths(paths):
    """ Yield files; directories are expanded to their (sorted) contents. """
    for path in paths:
        if os.path.isdir(path):
            for name in sorted(os.listdir(path)):
                yield os.path.join(path, name)
        else:
            yield path


def main():
    args = cli(sys.argv[0], sys.argv[1:])

    for infile in expand_paths(args.infiles):
        alignments = AlignIO.read(infile, format="fasta")

        id_ = os.path.split(os.path.splitext(infile)[0])[-1]

        fmt = format(alignments, "stockholm").split("\n", maxsplit=1)
        args.outfile.write(fmt[0])
        args.outfile.write(f"\n#=GF ID {id_}\n")
        args.outfile.write(fmt[1])
    return


if __name__ == "__main__":
    main()
