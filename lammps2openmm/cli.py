"""Command line interface for LAMMPS2OpenMM."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path
import sys

from . import convert, validate


def residue_block(value):
    try:
        size, name, count = value.split(":")
        size, count = int(size), int(count)
        if size > 0 and count > 0 and name.isascii() and name.isalnum() and len(name) <= 4:
            return size, name, count
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("Expected SIZE:NAME:COUNT with a 1–4 character residue name")


def element(value):
    atom_type, separator, symbol = value.partition(":")
    if separator and atom_type.isdecimal() and symbol:
        return int(atom_type), symbol
    raise argparse.ArgumentTypeError("Expected TYPE:SYMBOL, for example 3:H")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Convert AMBER-family LAMMPS data to OpenMM via AMBER files")
    parser.add_argument("--version", action="version", version="%(prog)s " + version("lammps2openmm"))
    commands = parser.add_subparsers(dest="command", required=True)
    convert_parser = commands.add_parser("convert", help="Write a prmtop and inpcrd")
    convert_parser.add_argument("snapshot", type=Path)
    convert_parser.add_argument("--residue-block", type=residue_block, action="append",
                                required=True, metavar="SIZE:NAME:COUNT")
    convert_parser.add_argument("--element", type=element, action="append", default=[],
                                metavar="TYPE:SYMBOL",
                                help="Element of an atom type whose mass does not identify it")
    convert_parser.add_argument("--out", type=Path, required=True)
    convert_parser.add_argument("--one-four-scaling", choices=("amber", "glycam"),
                                default="amber", help="Existing uniform 1-4 convention (default amber)")
    check_parser = commands.add_parser("validate", help="Compare LAMMPS and OpenMM energies")
    check_parser.add_argument("snapshot", type=Path)
    check_parser.add_argument("--amber", type=Path, required=True, help="Directory made by convert")
    check_parser.add_argument("--out", type=Path, required=True)
    check_parser.add_argument("--lmp", default="lmp", help="LAMMPS executable (default lmp)")
    check_parser.add_argument("--platform", default="CPU", help="OpenMM platform (default CPU)")
    check_parser.add_argument("--kspace", choices=("pppm", "ewald"), default="pppm",
                              help="LAMMPS reciprocal-space solver (default pppm)")
    check_parser.add_argument("--mix", choices=("arithmetic", "geometric", "sixthpower"),
                              help="pair_modify mix used by your simulation (default: assume arithmetic)")
    check_parser.add_argument("--special-bonds", metavar="ARGS",
                              help="special_bonds arguments used by your simulation, quoted "
                                   "(default: convention selected during convert)")
    check_parser.add_argument("--lj-tail", action=argparse.BooleanOptionalAction, default=True,
                              help="Enable LJ tail corrections in both engines (use --no-lj-tail for the cellulose example)")
    args = parser.parse_args(argv)

    try:
        if args.command == "convert":
            report = convert(args.snapshot, args.out, args.residue_block,
                             elements=dict(args.element), one_four_scaling=args.one_four_scaling)
        else:
            report = validate(args.snapshot, args.amber, args.out, lmp=args.lmp,
                              platform=args.platform, kspace=args.kspace,
                              mix=args.mix, special_bonds=args.special_bonds, lj_tail=args.lj_tail)
    except ModuleNotFoundError as error:
        if error.name != "openmm":
            raise
        print("Install lammps2openmm with the validation extra to use OpenMM.", file=sys.stderr)
        return 1
    except (OSError, ValueError, RuntimeError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 1

    print(json.dumps(report, indent=2))
    if args.command == "validate" and report["lammps_settings_source"] != "user":
        print(f"{parser.prog}: some LAMMPS settings were assumed, not checked against your "
              "simulation. Pass --mix and --special-bonds to check them.", file=sys.stderr)
    return 1 if report.get("comparison_passed") is False else 0
