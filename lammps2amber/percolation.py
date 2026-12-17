"""Compatibility module; use lammps2openmm.percolation."""
from lammps2openmm.percolation import *
from lammps2openmm import percolation as _implementation


def __getattr__(name):
    return getattr(_implementation, name)


if __name__ == "__main__":
    raise SystemExit(_implementation.main())
