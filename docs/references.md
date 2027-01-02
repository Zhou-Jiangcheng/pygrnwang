# References and citation

Cite the numerical method/backend actually used, and identify the
`pygrnwz` version or Git commit in the software and data description.
Record the Earth model, source convention, numerical parameters and
processing steps needed to reproduce the calculation. A package version
alone does not describe a Green's library.

## Backend methods

**QSEIS and stable Green's-function computation.**
Wang, R. (1999). A simple orthonormalization method for stable and efficient
computation of Green's functions. *Bulletin of the Seismological Society of
America*, **89**(3), 733–741.
[DOI: 10.1785/BSSA0890030733](https://doi.org/10.1785/BSSA0890030733).

**Static layered deformation with EDSTAT2027.**
Wang, R., Lorenzo-Martín, F., & Roth, F. (2003). Computation of deformation induced by earthquakes in a
multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP.
*Computers & Geosciences*, **29**(2), 195–207.
[DOI: 10.1016/S0098-3004(02)00111-5](https://doi.org/10.1016/S0098-3004(02)00111-5).

**Spherical/cylindrical harmonic calculation.**
Wang, R., & Wang, H. (2007). A fast converging and anti-aliasing algorithm
for Green's functions in terms of spherical or cylindrical harmonics.
*Geophysical Journal International*, **170**(1), 239–248.
[DOI: 10.1111/j.1365-246X.2007.03385.x](https://doi.org/10.1111/j.1365-246X.2007.03385.x).

**Spherical self-gravitating synthetic seismograms.**
Wang, R., Heimann, S., Zhang, Y., Wang, H., & Dahm, T. (2017).
Complete synthetic seismograms based on a spherical self-gravitating
Earth model with an atmosphere–ocean–mantle–core structure.
*Geophysical Journal International*, **210**(3), 1739–1764.
[DOI: 10.1093/gji/ggx259](https://doi.org/10.1093/gji/ggx259).

**QSEIS2027 and dynamic Coulomb failure stress.**
Zhou, J., Wang, R., & Zhang, Y. (2026). DynCFS: a program for modelling
dynamic Coulomb failure stress changes in layered elastic media.
*Geophysical Journal International*, 244(3), ggaf534.
[DOI: 10.1093/gji/ggaf534](https://doi.org/10.1093/gji/ggaf534).

Report the effects enabled in your run, such as self-gravity, physical
dispersion and the free surface. The cited methods can cover a wider range
of physics than a particular calculation.

## Travel times

Crotwell, H. P., Owens, T. J., & Ritsema, J. (1999). The TauP Toolkit:
Flexible seismic travel-time and ray-path utilities.
*Seismological Research Letters*, **70**, 154–160.
This is the citation requested by the
[TauP project](https://www.seis.sc.edu/TauP/).
Report the version used: this package bundles TauP 2.6.1 for its Java
bridge and uses the installed ObsPy version for its alternative backend.

If results use ObsPy processing or its travel-time backend, follow the
[ObsPy citation guidance](https://docs.obspy.org/citations.html) for the
components and version involved.

## Software and data

Record the package version and, for a source checkout, the commit. Archive the original model, generated inputs and a short script that reproduces the calculation.

- For EDSTAT2027 FULL keep `edstat2027.inp`, `edstat2027.json` and the six `.npy` arrays. Keep the six text tables for standalone reuse.
- For a dynamic library keep `green_lib_info.json`, source timing, sampling and frequency limits, degree or slowness bounds, filters, rotations and output units.

The [QSEIS2027 and QSSP2027 comparison](guides/backend-comparison.md)
uses the bundled AK135-FC velocities and densities with constant `Qp=600`
and `Qs=300`. Report these attenuation values and the model extent.
QSEIS2027 uses the first 24 numeric rows with Earth flattening and
QSSP2027 uses the full sphere. The scripts use a common 32 s moment-rate
pulse and compare 0–510 s after the origin at 300, 600 and 900 km.
The [source-time conventions](conventions.md#source-time-functions)
explain how the two scripts obtain the same physical pulse.

For a publication, replace demonstration settings with a documented
model and convergence study suited to the intended observations.

## Implementation references

The Python routines define moment conversion, waveform synthesis, rotation
and material normalization. For solver-specific conventions, consult the
following sources.

- {ref}`EDSTAT2027 <edstat-code>` builds the radial tables in `edbuild.f` and sums sources in `edsynth.f`.
- {ref}`QSEIS2027 <qseis-code>` implements the strain and stress kernels in `qswvint.f` and the input and output options in `qsgetinp.f`.
- {ref}`QSSP2027 <qssp-code>` selects the degree cutoff in `qpgrnspec.f`, sums the angular series in `qpwvint.f` and writes traces in `qpfftinv.f`.
