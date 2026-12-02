# Parameters and interfaces

This document lists parameters and interfaces only. It describes no research
method and asserts nothing about biological validity.

## Sequence record

`trna_core.normalize_record(record, options)` accepts a dict and returns a
normalized record.

| Field | Type | Notes |
| --- | --- | --- |
| `id` | string | 1-100 chars, no path separators or control characters |
| `sequence` | string | 8-510 nt of A/C/G/U (DNA T is converted and flagged) |
| `cca_mode` | `feature` / `mature` / `as_is` | `mature` requires and strips a terminal CCA |
| `position_labels` | string or string[] | one unique Sprinzl label per nucleotide; 34/35/36 must be consecutive |
| `metadata` | object | passthrough; unknown fields are merged here |

Returned keys include `sequence`, `display_sequence`, `length_nt`,
`gc_fraction`, `base_counts`, `normalization`, `position_map`,
`sequence_sha256`.

## Input formats

`parse_records(text, fmt, options)` with `fmt` in
`auto / sequence / fasta / csv / tsv`. `auto` picks FASTA when the text starts
with `>`, CSV/TSV when the first line contains a delimiter, otherwise a single
sequence. CSV/TSV require `id` and `sequence` columns. 1-10,000 records per
request, 2 MB maximum, unique ids required.

## Job options

`trna_jobs.validate_options(raw)` - unknown keys are rejected.

| Option | Type | Default | Meaning |
| --- | --- | --- | --- |
| `device` | `auto` / `cpu` / `cuda` | `auto` | compute device request |
| `checkpoints` | string[0..2] | `["bpRNA1m","RNAStrAlign"]` | secondary-structure heads |
| `include_per_nt` | bool | `true` | store the L x 768 matrix |
| `include_similarity` | bool | `false` | store the similarity preview |
| `vienna` | bool | `true` | request ViennaRNA energies/plots |
| `comparison_mode` | `alignment` / `position` | `alignment` | variant comparison strategy |

## HTTP request bodies

`POST /api/jobs`:

```json
{
  "project": "test",
  "text": ">id\nACGU...",
  "format": "auto",
  "input_options": {"cca_mode": "feature", "position_labels": "1 2 3 ..."},
  "options": {"device": "cpu", "vienna": false},
  "reference": {"id": "WT", "sequence": "ACGU...", "cca_mode": "feature"}
}
```

`POST /api/projects`: `{"name": "<project name>"}`.
`POST /api/numbering`: `{"action": "get"|"run", "job_id", "context_sha256",
"parent_sha256"}`.
`POST /api/tertiary/compare`: two sampled structure references plus a fit range.
`POST /api/tertiary/generate` / `batch` / `queue`: tertiary generation and
admission control; disabled unless `tertiary.pilot_manifest` is configured.

## Server configuration

| Key | Env | Default | Meaning |
| --- | --- | --- | --- |
| `data_root` | `TRNA_DATA_DIR` | `./.trna-data` | base directory for state |
| `jobs_root` | - | `<data_root>/jobs` | job store |
| `cache_root` | - | `<data_root>/cache` | HF/Torch cache |
| `temp_root` | - | `<data_root>/tmp` | scratch |
| `host` | `TRNA_HOST` | `127.0.0.1` | bind address |
| `port` | `TRNA_PORT` | `8765` | bind port, 0 = ephemeral |
| `token` | `TRNA_TOKEN` | empty | enables `X-RNA-Token` on `/api/*` |
| `molstarDir` | `TRNA_MOLSTAR_DIR` | empty | absolute Mol* directory |
| `toolsDir` | `TRNA_TOOLS_DIR` | repo root | root for numbering provenance checks |
| `tertiary` | - | `{}` | tertiary pilot configuration |
| `checkpoint_root` | - | placeholder | directory holding structRFM checkpoints |
| `checkpoint_files` | - | placeholder | name -> `{"sha256"}` map |
| `base_checkpoint` | - | placeholder | extracted backbone directory |
| `base_model_sha256` | - | placeholder | backbone weight hash |
| `source_root` | - | placeholder | structRFM source tree |
| `fold_interface_dir` | - | placeholder | folding interface directory |
| `vienna_python` | - | `<current interpreter>` | interpreter that imports ViennaRNA |
| `structrfm_commit`, `folding_commit` | - | placeholder | provenance only |

Optional external tool locations: `TRNA_SPRINX_PYTHON`, `TRNA_CMALIGN`,
`TRNA_NVIDIA_SMI`, `TRNA_VIENNA_TMP`.

## DSH plugin configuration

| Key | Required | Meaning |
| --- | --- | --- |
| `stateDir` | no | absolute DSH state directory (defaults to OS temp dir) |
| `trna.runtimeConfig` | for inference | absolute path to the server config file |
| `trna.python` | for inference | absolute interpreter path |
| `molstarDir` | no | absolute Mol* directory |

Routes registered by the plugin: `/trna-api` (prefix), with `/trna-api/health`
and `/trna-api/trna/*`. Client tab id `trna`, label `structRFM-tRNA`.

## Health payload

```json
{
  "ok": false,
  "status": "degraded",
  "module": "structrfm-trna",
  "version": "0.1.0",
  "max_length_nt": 510,
  "auth_required": false,
  "molstar_configured": false,
  "model_files_present": false,
  "loaded_models": [],
  "device": null,
  "reasons": ["..."]
}
```

`ok` is true only when the checkpoints are present and the engine is not
degraded.
