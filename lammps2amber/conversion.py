"""Compatibility module; use lammps2openmm.conversion."""
from lammps2openmm.conversion import *
from lammps2openmm import conversion as _implementation


def __getattr__(name):
    return getattr(_implementation, name)
