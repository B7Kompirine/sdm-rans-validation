# RANS validation on the Standard Dynamics Model at Mach 0.6

Case set-ups, post-processing scripts and results for the paper

> **RANS Validation on the Standard Dynamics Model at Mach 0.6: Mesh Sensitivity of the Tail Load, Support Effects and a Low-Incidence Pitching-Moment Discrepancy**
> Mustafa Kiracoglu, 2026. PDF: [`makale/m4_sdm_makale/main.pdf`](makale/m4_sdm_makale/main.pdf)

Steady RANS solutions (OpenFOAM v2512, `rhoSimpleFoam`, k-ω SST, wall functions) of the NRC/AGARD Standard Dynamics Model, compared with NASA TM-86717 wind-tunnel data under ASME V&V 20. 17 solutions on 7 meshes, with and without a sting.

## Contents

| Path | Content |
|---|---|
| `makale/m4_sdm_makale/` | Paper source (`main.tex`), bibliography, PDF |
| `makale/m4_sdm_cfd_rapor/` | `rapor_sekil.py` (figures and V&V numbers), figures in `fig_en/` |
| `cfd/sdm/sablon/` | Case template: `system/`, `constant/` (geometry STL files, thermophysical properties), `0.orig/` |
| `cfd/sdm/ag.sh` | Mesh generation (`ag.sh kaba\|orta\|ince [yapı]`: coarse, medium, fine) |
| `cfd/sdm/kos.sh` | Run script (`kos.sh <mesh> <alpha> <beta> <iterations>`) |
| `cfd/sdm/katsayi.py`, `ozet.py` | Coefficients from force and moment histories; `sonuc/ozet.csv` |
| `cfd/sdm/sonuc/<case>/` | Force, moment, residual and y+ histories (`postProcessing/`), flow direction (`yon`), coefficient summary |
| `veri/sdm/` | TM-86717 Table 2 and RTO-TR-26 data used in the figures |

Case names follow `<mesh>_<model>_a<alpha>_b<beta>`: `kaba` coarse, `orta` medium, `ince` fine; `v2` second mesh family; `yarim` half model; `sting` with support.

## Reproduce

Requires OpenFOAM v2512 (WSL Ubuntu 24.04 was used), Python 3 with NumPy and Matplotlib, 8 cores.

```
bash cfd/sdm/ag.sh ince v2_yarim_sting      # mesh
bash cfd/sdm/kos.sh ince_v2_yarim_sting 5 0 3000
python -I cfd/sdm/ozet.py 500                # last-500-iteration averages
RAPOR_DIL=en python -I makale/m4_sdm_cfd_rapor/rapor_sekil.py
```

Scripts and comments are in Turkish. Surface dumps (`yuzey/`) used for the component-load and surface-pressure figures are not included; the figures themselves are in `fig_en/` and the dumps can be regenerated with `cfd/sdm/yuzey_al.sh`.

## Status

The finest-mesh solution at α = 10° was still drifting after 4000 iterations, and no transition-model solution exists yet. The paper states both limits.

## Licence

Code: MIT. Paper text, figures and data tables: CC BY 4.0. See `LICENSE`.
