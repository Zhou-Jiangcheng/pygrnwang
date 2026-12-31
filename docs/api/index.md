# API reference

This reference defines the documented support surface for pygrnwang. Import objects from their modules; the package root does not re-export the whole API.

For new calculations, use [QSEIS2027](../backends/qseis2027.md) for a layered half-space or [QSSP2027](../backends/qssp2027.md) for a spherical Earth.

**Not recommended** for new calculations — QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020, QSSP2020, EDGRN and EDCMP. The earlier interfaces remain available for existing libraries.

QSEIS06 and SPGRN2012 are also deprecated. When changing backends, rebuild the library and revalidate numerical settings, source and time conventions, and results.

```python
from pygrnwang.create_qseis2027_bulk import pre_process_qseis2027
from pygrnwang.read_qseis2027 import seek_qseis2027
from pygrnwang.create_qssp2027_bulk import pre_process_qssp2027
from pygrnwang.read_qssp2027 import seek_qssp2027
```

The explicit [public API manifest](public-api.json) lists 99 functions, classes and methods. It is reviewed when interfaces are added; documentation builds verify that every entry exists and every argument is documented. Names without a leading underscore are not automatically part of this surface.

```{eval-rst}
.. autosummary::
   :nosignatures:

   pygrnwang.create_qseis2025_bulk.pre_process_qseis2025
   pygrnwang.read_syn.read_syn
   pygrnwang.read_qseis2025.seek_qseis2025
   pygrnwang.read_spgrn2020.GridGFCache
   pygrnwang.read_edcmp.seek_edcmp2
   pygrnwang.pytaup.cal_first_p_s
   pygrnwang.focal_mechanism.check_convert_fm
```

```{toctree}
:maxdepth: 2

builders
readers
traveltimes
science
advanced
```

Numerical choices, units and complete runnable workflows are explained in the user guides and backend tutorials. Reference pages describe actual behavior, including historical parameter defaults that require an explicit model path in practice.
