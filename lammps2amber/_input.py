"""Compatibility module; use lammps2openmm._input."""
from lammps2openmm._input import *
from lammps2openmm import _input as _implementation


def __getattr__(name):
    return getattr(_implementation, name)
