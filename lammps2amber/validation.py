"""Compatibility module; use lammps2openmm.validation."""
from lammps2openmm.validation import *
from lammps2openmm import validation as _implementation


def __getattr__(name):
    return getattr(_implementation, name)
