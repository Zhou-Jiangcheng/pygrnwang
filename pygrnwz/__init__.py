"""Build and read Green's function libraries with the three 2027 solvers.

Use EDSTAT2027 for static fields, QSEIS2027 for a layered half-space and
QSSP2027 for a spherical Earth. The readers expect the matching solver's
library layout. Rebuild earlier backends' tables before using these APIs.
"""

__version__ = "4.0.1"
