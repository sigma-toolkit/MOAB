""" 
Name

PyMOAB: A Python interface to Argonne National Lab's Mesh Oriented dAtaBase (MOAB)
====

Description
-----------

PyMOAB provides a means of interactively interrogating, modifying, and generating 
MOAB mesh files.

Much of the core functionality of MOAB has been implemented in the core.Core
module. Interaction with this is intended to be largely analogous to interaction
with MOAB via its native C++ API though some modifications have been made to
allow for interaction with the interface using the various native Python
constructs such as lists, tuples, etc.
"""

from importlib.metadata import version, PackageNotFoundError
from .paths import *

# The distribution is "pymoab" on PyPI; wheels built before the rename were
# named "MOAB".
for _dist in ("pymoab", "MOAB"):
    try:
        __version__ = version(_dist)
        break
    except PackageNotFoundError:
        pass
else:
    __version__ = "unknown"
del _dist

