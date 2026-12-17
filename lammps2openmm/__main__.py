import sys

from .cli import main

sys.argv[0] = "lammps2openmm"
raise SystemExit(main())
