# API reference

Import each function from the module that provides it. The examples below show where to find the static and dynamic builders and readers.

For static calculations in a layered elastic half-space, we recommend [EDGRN and EDCMP](../backends/edgrn_edcmp.md). For dynamic calculations, we recommend [QSEIS2027](../backends/qseis2027.md) for a layered half-space and [QSSP2027](../backends/qssp2027.md) for a spherical Earth.

QSEIS06, QSEIS2025, SPGRN2012, SPGRN2020 and QSSP2020 are **not recommended** for new dynamic calculations. Their interfaces remain available for existing libraries.

QSEIS06 and SPGRN2012 are also deprecated. When changing backends, rebuild the library and revalidate numerical settings, source and time conventions, and results.

```python
from pygrnwang.create_edgrn_bulk import pre_process_edgrn2
from pygrnwang.create_edcmp_bulk import pre_process_edcmp2
from pygrnwang.read_edcmp import seek_edcmp2, seek_edcmp2_bulk

from pygrnwang.create_qseis2027_bulk import pre_process_qseis2027
from pygrnwang.read_qseis2027 import seek_qseis2027
from pygrnwang.create_qssp2027_bulk import pre_process_qssp2027
from pygrnwang.read_qssp2027 import seek_qssp2027
```

Use the [builder guide](builders.md) to prepare a library and the
[reader guide](readers.md) to obtain static responses, synthesize waveforms or inspect basis traces.
The following utilities work across backends.

```{eval-rst}
.. autosummary::
   :nosignatures:

   pygrnwang.read_syn.read_syn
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
