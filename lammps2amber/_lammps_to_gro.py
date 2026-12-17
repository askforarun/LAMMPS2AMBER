"""Compatibility module; use lammps2openmm._lammps_to_gro."""
from lammps2openmm._lammps_to_gro import *
from lammps2openmm import _lammps_to_gro as _implementation


def __getattr__(name):
    return getattr(_implementation, name)
