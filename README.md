# brdfkit

[![tests](https://github.com/Pero1031/brdfkit/actions/workflows/tests.yml/badge.svg)](https://github.com/Pero1031/brdfkit/actions/workflows/tests.yml)

Tools for measured BRDF tables (MERL, KAIST pBRDF 2020, hpBRDF 2025): loading, PCA compression for renderers,
and decomposition of the polarimetric data into physical quantities.
**Start with [docs/WALKTHROUGH.md](docs/WALKTHROUGH.md)**: from the downloaded hpBRDF tables to edited spectral, polarized materials.
Research code. The code is MIT; each dataset has its own terms ([LICENSES.md](LICENSES.md)).

![Material swap and gloss knob on measured aluminium](assets/material_edits.jpg)

*Top: the lobe shape of measured aluminium with the colour, reflectance and polarization of other measured materials
(`brdfkit swap`). Bottom: the same aluminium roughened with the gloss knob (`brdfkit gloss`); labels give the
GGX-equivalent roughness and the lobe's half width. Rendered with the spectral build of GoLD_rayt.*

## What it does

| Feature | Command | Description |
|---|---|---|
| Loading | `brdfkit.io.load(path)` | `.hpbrdf` / `.pbsdf` (Mitsuba tensor_file), `.mat` (KAIST 2020), `.binary` (MERL) into one `BRDFTable` |
| PCA compression | `compress`, `eval` | A short latent vector per angular bin (hpBRDF: 13 GB → 231 MB). [PCA](docs/PCA.md) |
| Export for renderers | `export` | `.hpbpca`, read by one C++17 header, [`cpp/hpbrdf_pca.hpp`](cpp/hpbrdf_pca.hpp) |
| Corrected tables for Mitsuba 3 | `to-mitsuba` | A measured table or a factor model as a `tensor_file` for `measured_polarized`, with the quirks below corrected. [MITSUBA](docs/MITSUBA.md) |
| Quirks of a measured table | `quirks`, `floor`, `calibrate`, `slots` | What to check before using a table: the floor, the radiometric scale, the light/camera slots and more. [QUIRKS](docs/QUIRKS.md), [FLOOR](docs/FLOOR.md), [CALIBRATION](docs/CALIBRATION.md), [SLOTS](docs/SLOTS.md) |
| Polarimetric analysis | `lu-chipman` | Lu–Chipman decomposition compared with Fresnel and thin-film models. [LU_CHIPMAN](docs/LU_CHIPMAN.md) |
| Inter-material PCA | `merl-pca`, `merl-project` | Matusik 2003-style PCA across the 100 MERL materials, and a measured table placed in that space. [MERL_PCA](docs/MERL_PCA.md), [HPBRDF_ON_MERL](docs/HPBRDF_ON_MERL.md) |
| Material editing | `factor`, `edit`, `swap`, `gloss` | Split a table into lobe shape, spectrum and polarization, then edit them: move the lobe along the MERL PCA, swap colour and polarization between materials, roughen to a target width. [FACTOR](docs/FACTOR.md), [LATENT_EDIT](docs/LATENT_EDIT.md), [SWAP](docs/SWAP.md), [GLOSS](docs/GLOSS.md) |
| Surface and body by polarization | `umov`, `predict` | Separate the surface reflection of a coloured plastic from its body, and predict an unmeasured plastic from one spectrum. [UMOV](docs/UMOV.md), [PREDICT](docs/PREDICT.md) |
| Other analyses | `ellipso`, `eyes`, `bounce` | Identify a metal from the specular phase; what near-infrared and polarization cameras see; where RGB rendering breaks under inter-reflection. [ELLIPSO](docs/ELLIPSO.md), [EYES](docs/EYES.md), [BOUNCE](docs/BOUNCE.md) |
| GoLD_rayt integration | [`integrations/gold_rayt/`](integrations/gold_rayt/) | `Material` implementation and integration steps |

## Usage

```bash
pip install -e .            # numpy, scipy (add .[plot] for figures)
python tests/run_tests.py   # self-checks on synthetic data (and the real loaders when the files are present)

python -m brdfkit info     data/kaist/hpbrdf/Aluminum.hpbrdf
python -m brdfkit compress data/kaist/hpbrdf/Aluminum.hpbrdf out/pca/Aluminum_pca.npz --k1 8 --k2 32
python -m brdfkit export   out/pca/Aluminum_pca.npz out/pca/Aluminum.hpbpca
```

Every command is `python -m brdfkit <command>`; `--help` lists the options. Datasets are not included (see
[LICENSES.md](LICENSES.md)). The examples and the optional real-data tests expect `data/kaist/hpbrdf/Aluminum.hpbrdf`
and the MERL `.binary` files in `data/merl/`, or set `BRDFKIT_HPBRDF` / `BRDFKIT_MERL_DIR` for the tests.

From Python:

```python
from brdfkit.io import load
from brdfkit.decode import PCADecoder

t = load('data/merl/aluminium.binary')          # BRDFTable: axes, channels, values (or an iterator over phi_d slices)
dec = PCADecoder('out/pca/Aluminum_pca.npz')
r = dec.eval(to_light, to_view, 550.0)          # m00 (f_r without the cosine term), Mueller matrix M, reference vectors x_in / x_out
```

## Conventions

Directions are in the local shading frame (normal = +z): `to_light` (surface → light) and `to_view` (surface → viewer).
The Rusinkiewicz coordinates and the Mueller-matrix frames are those of the Mitsuba 3 `measured_polarized` plugin,
with reference vectors in the plane of reflection. `geometry.mueller_to_sp` rotates into the (s, p) bases of GoLD_rayt.
Details at the top of `brdfkit/geometry.py` and `cpp/hpbrdf_pca.hpp`.
