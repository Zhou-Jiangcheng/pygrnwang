# EDGRN → EDCMP: static deformation

**Recommended for static calculations in a layered elastic half-space.** The EDGRN and EDCMP workflow returns the deformation caused by a prescribed dislocation, without a time axis.

[EDSTAT2027](edstat2027.md) combines these steps in one executable. Use its FULL basis to retain the isotropic moment and all three force components. The five dislocation mechanisms described here span only the trace-free tensor subspace.

EDGRN computes static Green's tables in a layered elastic half-space.
EDCMP combines those tables for dislocation sources. The Python library
workflow builds five basis dislocations and synthesizes static
displacement, strain, stress or tilt at a query point.

The mathematical derivation covers [EDGRN and the layered Green’s functions](edgrn-derivation.md) and [EDCMP and the displacement and stress from a finite fault](edcmp-derivation.md).

The two standalone executables also expose the six-table option. In the EDGRN input replace the three output filenames and their directory with `FULL './'`. In EDCMP use the [POINTS block](edstat2027.md), followed by the model selector `1` and the table directory `'./'` on separate lines. For a single configuration and direct Python access use EDSTAT2027.

## Complete layered calculation

```console
python examples/edgrn_edcmp.py
```

The script builds the EDGRN tables, runs EDCMP, converts the outputs
to binary and scales the resulting displacements by seismic moment.

```{literalinclude} ../../examples/edgrn_edcmp.py
:language: python
:caption: Complete layered EDGRN and EDCMP workflow
```

```{figure} ../_static/examples/edgrn_edcmp.png
:alt: Static east, north and up displacement versus epicentral distance.

Static displacement in metres. There is no time axis or sampling interval.
```

The model uses the first 24 numeric rows. The EDCMP grid contains 10 and
11 km and the example queries 10 km. EDGRN adds an internal depth at
12 km for interpolation because a dipping rectangle's centre lies below
its top edge. Both stages use distances 0, 30, 60, 90 and 120 km.
The plots query the interior 30/60/90 km points.

The default output is `examples/output/edgrn_edcmp/` with `disp.npz`,
`disp.png` and `summary.json`. The saved array has shape `(3, 3)`:
one E/N/up vector per queried distance.

## Parameters and two-stage consistency

Keep source depth range/increment, receiver depth list, distance
range/increment and root directory consistent between EDGRN and EDCMP.
The wrappers accept km and convert the backend inputs to metres.
Pass the same requested source depths to both preprocessors. Only EDGRN
adds the extra node, one grid interval below the deepest requested node.
You can set `processes_num` independently for each stage.

`wavenumber_sampling_rate` is a dimensionless oversampling factor for
EDGRN integration. Fractional values are supported. Check convergence
for your geometry and material model.

`layered=True` makes EDCMP use EDGRN's `edgrn.ss`, `edgrn.ds` and
`edgrn.cl`. The low-level EDCMP writer also has a homogeneous half-space
mode with `layered=False` and `lam`/`mu` in Pa. Layered mode uses a
1 m × 1 m rectangle with 1 m slip. Half-space mode uses a unit-potency
point source (1 m³, Okada's DC3D0). The complete tutorial
uses the layered mode and the model-based normalization.

The four `output_observables` positions are displacement, strain,
stress and tilt. The example selects `(1, 0, 0, 0)`. To build another
quantity, enable its flag before calculation and request its corresponding
`output_type` from the reader.

## Normalize the static response

EDCMP readers normalize a supplied mechanism to scalar moment 1, regardless
of whether the mechanism contains an explicit `M0`. The example requests
the default `times_mu=False` kernel and then multiplies by `10^15 N m`.

With `times_mu=False`, the reader divides by the source shear modulus
in Pa. Set `model_name` to the generated **four-column `noQ.nd`** for
the example model. The default is the built-in `ak135fc`. The reader
rejects six-column propagation files and does not look up `mu` in
`green_lib_info.json`. For a homogeneous half-space, supply a model
with the same shear modulus used by EDCMP.

Alternatively, `times_mu=True` retains unit-slip, unit-area basis values.
Combined with `area_km_sq=A` and an external slip factor in metres, it
gives the corresponding dislocation response. The bulk reader accepts
`area_km_sq_arr` and `slip_m_arr` as lists or arrays with one value per
query. Both readers convert areas from km² to m². Do not multiply the
area- and slip-scaled result by `M0` again.
See the full [normalization contract](../conventions.md#edcmp-normalization).

`check_convert_pure_dp=True` projects source shape to a double couple.
Disabling it preserves a normalized tensor shape within the five-basis
representation; it does not restore input magnitude or create an
isotropic-source basis.

## Files and result interpretation

EDGRN stores its tables under `edgrn2/<receiver>/`. EDCMP stores each
basis response under `edcmp2/<source>/<receiver>/<basis>/`, with depths
in km and basis indices 0–4.

- `seek_edcmp2` reads the local `<output>.bin` when available and
  otherwise uses `hs.<output>`.
- `seek_edcmp2_bulk` requires the combined `edcmp2_<output>.bin` in the
  library root. Run `convert_pd2bin_edcmp2_all` after a sequential or
  MPI calculation. The local parallel builder converts by default.

The table gives component order and units after physical scaling.

| Output | `rotate=True` | `rotate=False` | Unit |
| --- | --- | --- | --- |
| `disp` | E, N, U | R, T, U | m |
| `strain` | EE, EN, EU, NN, NU, UU | RR, RT, RU, TT, TU, UU | dimensionless |
| `stress` | EE, EN, EU, NN, NU, UU | RR, RT, RU, TT, TU, UU | Pa |
| `tilt` | E, N | R, T | rad |

These are static results, not the final sample of a dynamic waveform
with an arbitrary time window. A comparison with dynamic late-time
response requires matching source normalization, half-space physics,
converged low-frequency content and a sufficiently long trace.

## Thin layers and receivers on the source axis

EDGRN uses the small-argument P–SV propagator when $|kh|\le 10^{-3}$, where $k$ is the horizontal wavenumber and $h$ is the propagation step. A source or receiver close to an interface can create a short step even in a thick layer. The [propagator derivation](edgrn-derivation.md) explains the traction-to-displacement scaling.

For a receiver directly above or below a point source, start the EDGRN distance grid at zero. EDCMP uses the dip-slip table's radial derivative to recover [both tilt components](edcmp-derivation.md). The horizontal distance is measured from each subfault centre. The Python layered basis uses 1 m squares, so a zero distance from the reference corner need not put the receiver on the axis.

If the log reports `approximate axis values`, check the first radius and the source depths used in the interpolation. The first available or substituted radial sample can only give an approximation. A point source at the receiver itself is singular. See [verification cases](../validation.md).

## Check an existing library

Recompile both programs after updating the sources. If an old EDGRN run may have used the small-argument branch, rebuild the tables and all downstream EDCMP responses in a fresh library. A finite value can still be wrong. If the tables are known to be unaffected and only the axis tilt needs correction, rerun EDCMP with `check_finished=False` and regenerate the binary files. The table layout and reader are unchanged. The analytical homogeneous half-space path bypasses both corrections.

Run `check_grnlib_edgrn2` for the tables and `check_grnlib_edcmp2` for the
responses. The latter checks combined binary files only when present.
It flags ignored sources or distances in `.finished` and `.failed` logs.
An old job can have the expected number of rows even when EDCMP skipped
the deepest source. Without the logs, a file-size check cannot detect
that loss.

For affected libraries, repeat both preprocessing and calculation stages
in a fresh directory, then regenerate the combined binaries. Check
distance coverage separately if the log mentions ignored distances.
The extra depth only extends the vertical grid.

Use updated EDGRN and EDCMP executables for paths containing spaces or
for the full 401 requested source depths plus the extra interpolation
depth. Older executables can truncate paths at a space or reject the
402nd depth.
