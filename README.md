# structRFM-tRNA

A local tRNA workbench. It takes tRNA sequences, runs the optional structRFM model
stack to predict secondary structure and 768-dimensional representations, adds
ViennaRNA folding energies, compares variants against a reference tRNA, and
packs everything into a reproducible feature bundle. It runs **both** as a DSH
plugin and as a plain standalone web application with no DSH installed.

Sequence parsing, the job model, comparison, the Sprinzl/annotation views and all
exports are standard-library Python. The scientific stack (torch, structRFM,
BPfold, ViennaRNA, sprinx) is optional: when it is missing the server still
starts, serves the whole interface, and reports `status: degraded` on `/health`.

## What it does

* Input: pasted sequence, FASTA, CSV or TSV (8-510 nt, A/C/G/U or DNA T).
* Jobs: one job per submitted batch, with durable status, cancel/retry and history.
* Secondary structure: structRFM checkpoints (bpRNA1m / RNAStrAlign) plus
  ViennaRNA MFE and ensemble free energy, with sanitized SVG structure plots.
* Features: CLS vector, per-nucleotide matrix (L x 768), per-region means and an
  optional inner-product similarity preview.
* Comparison: global alignment or equal-length positional comparison against a
  reference; per-mutation table and variant-to-reference coordinate map.
* Exports: a zip feature bundle per job, plus TSV/JSON views for numbering and
  phenotype summaries.
* Optional 3D: a tertiary comparison page that uses a **user-provided** Mol*
  distribution; nothing 3D-related is bundled.

The web interface ships in Chinese; identifiers, JSON fields and this
documentation are English.

## Quickstart A - standalone web app (no DSH)

```bash
git clone <your-fork-url> structrfm-trna && cd structrfm-trna
python -m pip install -r requirements.txt     # optional: only if you want inference
python server/app.py
```

Open `http://127.0.0.1:8765/`. Without model files the header badge shows the
degraded state and `/health` returns `"status": "degraded"`; parsing, jobs, the UI and the
demo sequences all still work.

With an explicit config:

```bash
cp config.example.json config.json     # edit the placeholders
python server/app.py --config config.json
# or: TRNA_CONFIG=config.json python server/app.py
```

Choose a different address/port with `TRNA_HOST` / `TRNA_PORT`, or `--config`.

## Quickstart B - DSH plugin

1. Put this repository where DSH can load it as a plugin (its `package.json` and
   `dsh/index.js` are the plugin entry).
2. Merge `cordis.patch.yml` into your DSH cordis patch file:

```yaml
- insert:
    - id: dsh-structrfm-trna
      name: dsh-structrfm-trna
      config: {}
```

3. Optional plugin config (any supplied path must be absolute; `stateDir` defaults to an OS temp directory):

```json
{
  "stateDir": "/absolute/path/to/dsh-state",
  "trna": {
    "runtimeConfig": "/absolute/path/to/config.json",
    "python": "/absolute/path/to/python"
  },
  "molstarDir": "/absolute/path/to/molstar"
}
```

The plugin registers the route prefix `/trna-api` and the client tab
**structRFM-tRNA**. `trna.python` and `trna.runtimeConfig` are only needed when you want
real inference; without them the tab still opens and the API returns a clear 503.

## Dependency matrix

| Component | Needed for | Required? |
| --- | --- | --- |
| Python 3.10+ standard library | UI, parsing, jobs, comparison, exports, demo | always |
| numpy | inference arrays, tertiary geometry, similarity | for inference / 3D |
| torch, transformers | loading structRFM checkpoints | for inference |
| structRFM package + BPfold | secondary-structure head | for inference |
| ViennaRNA (`vienna_python`) | MFE/ensemble energies and SVG plots | optional |
| sprinx + Infernal `cmalign` | Sprinzl numbering | optional |
| Mol* distribution | `/vendor/*` and `/tertiary.html` viewer | optional, user-supplied |
| Node.js >= 18 | DSH plugin host only | only for DSH mode |

No model weights, no datasets and no runtime state are shipped in this
repository.

## Configuration and environment

The server reads a JSON config file (`--config` or `TRNA_CONFIG`), then applies
environment overrides. Relative paths in a config file resolve against the
process working directory.

| Key | Environment | Default | Meaning |
| --- | --- | --- | --- |
| `data_root` | `TRNA_DATA_DIR` | `./.trna-data` | root for derived directories |
| `jobs_root` | - | `<data_root>/jobs` | durable job store |
| `cache_root` | - | `<data_root>/cache` | HF/Torch cache |
| `temp_root` | - | `<data_root>/tmp` | scratch space |
| `host` | `TRNA_HOST` | `127.0.0.1` | bind address |
| `port` | `TRNA_PORT` | `8765` | bind port (0 = ephemeral) |
| `token` | `TRNA_TOKEN` | empty | when set, `/api/*` and `/health` require `X-RNA-Token` |
| `molstarDir` | `TRNA_MOLSTAR_DIR` | empty | absolute path to Mol* assets; empty disables `/vendor/*` |
| `toolsDir` | `TRNA_TOOLS_DIR` | repo root | root used to validate numbering provenance |
| `tertiary` | - | `{}` | tertiary pilot manifest/state; empty disables 3D generation |
| `checkpoint_root`, `base_checkpoint`, ... | - | placeholders | structRFM engine inputs, see `config.example.json` |

Additional tool locations for optional stages:

| Environment | Purpose |
| --- | --- |
| `TRNA_SPRINX_PYTHON` | interpreter that can import sprinx (default: current interpreter) |
| `TRNA_CMALIGN` | Infernal `cmalign` binary (default: `cmalign` on PATH) |
| `TRNA_NVIDIA_SMI` | GPU probe binary (default: `nvidia-smi` on PATH) |
| `TRNA_VIENNA_TMP` | scratch directory for the ViennaRNA helper (default: OS temp) |
| `PYTHON` | interpreter used by the DSH plugin launcher |

## HTTP API

| Method | Path | Returns |
| --- | --- | --- |
| GET | `/` | the sequence-analysis UI |
| GET | `/tertiary.html` | the 3D comparison UI |
| GET | static UI assets | JS/CSS/JSON next to `index.html` |
| GET | `/vendor/molstar.js`, `/vendor/molstar.css` | Mol* assets, or 503 when `molstarDir` is unset |
| GET | `/health` | 200, `ok`, `status` (`ok`/`degraded`), model and config facts |
| GET | `/api/jobs` | job list |
| GET | `/api/jobs/{id}` | job detail (32 hex chars) |
| GET | `/api/jobs/{id}/items/{i}` | one result item |
| GET | `/api/jobs/{id}/reference` | reference record |
| GET | `/api/jobs/{id}/export` | zip feature bundle |
| GET | `/api/projects` | project list |
| POST | `/api/projects` | `{"name": "..."}` |
| POST | `/api/jobs` | `{"text", "format", "input_options", "options", "reference", "project"}` |
| POST | `/api/jobs/{id}/cancel`, `.../retry` | job control |
| GET | `/api/tertiary` | tertiary catalog |
| GET | `/api/tertiary/{sample}/(pdb|geometry|qc)` | structure, geometry or QC report |
| POST | `/api/tertiary/compare`, `/mutation-reference`, `/annotation` | rigid comparison helpers |
| POST | `/api/tertiary/generate`, `/batch`, `/queue` | tertiary generation and queue control |
| POST | `/api/tertiary/{sample}/(start|cancel)` | per-sample fold control |
| POST | `/api/numbering`, `/api/numbering/export` | Sprinzl numbering and TSV export |

`options` defaults: `device=auto`, `checkpoints=[bpRNA1m, RNAStrAlign]`,
`include_per_nt=true`, `include_similarity=false`, `vienna=true`,
`comparison_mode=alignment`. Input accepts `cca_mode` of `feature` / `mature` /
`as_is` and optional `position_labels`.

## Repository layout

```
core/       ported analysis modules (trna_*.py), standard library at import time
server/     app.py - standalone HTTP service and DSH handshake mode
web/        the UI (analysis, studio, phenotype, queue, tertiary compare)
dsh/        DSH plugin: host routes, client tab, service launcher, local HTTP
examples/   the only bundled sequences: E. coli tRNA-Lys(UUU) and an ochre suppressor
tests/      standard-library unit tests for parsing and comparison logic
docs/       ARCHITECTURE.md, PARAMETERS.md
```

## Examples

`examples/wt-tRNA-Lys-UUU.json` and `examples/ochre-suppressor-UUA.json` are the
public textbook demo described in `examples/README.md`. The UI button
"load example" loads exactly this pair.

## Limitations

* Research and teaching tool only. No clinical, diagnostic or quantitative
  claim is made; predictions are computational and not experimentally validated.
* Model weights, checkpoints, Mol* assets and any experimental data are **not**
  distributed here. Degraded mode is expected on a fresh clone.
* The tertiary 3D page needs a user-supplied Mol* distribution and a tertiary
  configuration; `/vendor/*` answers 503 until `molstarDir` is set.
* Sprinzl numbering is a bounded structural model, not a biological validation;
  exported tables carry `biologically_validated=false`.
* This port keeps the analysis API, job model and export formats of the original
  internal tool; only imports, paths, configuration and packaging were adapted.

## Citation

If you use structRFM predictions or embeddings from this workbench, please cite the original model paper.

Zhu, H. et al. An open structure-guided RNA foundation model for generalizable prediction. *Nature* (2026). [doi:10.1038/s41586-026-11210-2](https://www.nature.com/articles/s41586-026-11210-2)

## Licence

MIT - see `LICENSE`. Copyright (c) 2026 structrfm-trna contributors.
