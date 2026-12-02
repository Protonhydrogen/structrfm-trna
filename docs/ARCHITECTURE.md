# Architecture

## Layers

```
              +---------------------------+
 browser  --> |  web/  (static UI)        |
              |  trna.html, tertiary.html |
              +-------------+-------------+
                            | fetch (same origin)
              +-------------v-------------+
 DSH client ->|  dsh/index.js             |  route prefix /trna-api  (DSH mode)
              |  assets, CSP, /vendor/*   |
              +-------------+-------------+
                            | HTTP on 127.0.0.1:<ephemeral>
              +-------------v-------------+        +------------------+
              |  server/app.py            | <----> | core/trna_*.py   |
              |  auth, routes, engine     |        | analysis modules |
              +-------------+-------------+        +------------------+
                            |
                    <data_root> state (jobs, cache, numbering, tertiary)
```

* **core/** - the ported analysis layer. Import-time dependency is the Python
  standard library only (`trna_core`, `trna_jobs`, `trna_compare`); numpy and the
  model stack are imported lazily inside the modules that need them.
* **server/app.py** - the only process that touches state on disk. It owns
  authentication, HTTP routing, the job store and the optional inference engine.
* **dsh/** - the DSH plugin. It never re-implements analysis: it launches the
  same `server/app.py` and proxies `/trna-api/trna/*` to it, adding the private
  `X-RNA-Token` header. It also serves the static UI and, when configured, the
  user-provided Mol* assets.
* **web/** - plain ES modules, no build step. `trna.js` is the analysis page,
  `tertiary.js` the 3D comparison page; `studio.js`, `phenotype-*`, `queue-view.js`,
  `projects.js` and `focus-layout.js` are feature panels imported by them.

## Request flow

1. The browser POSTs a batch to `/api/jobs` with `text`, an input format,
   `input_options` and `options`.
2. `server/app.py` parses the records with `trna_core.parse_records` (validation,
   DNA->RNA, CCA handling, position map) and hands them to `JobStore`.
3. `JobStore` runs one worker thread. For each record it calls the engine's
   `analyze()`, then writes results and exports atomically.
4. The UI polls `/api/jobs/{id}` and renders items, structures, comparison and
   provenance.

In DSH mode the identical flow happens one hop later: the plugin's host route
forwards to the local service, so both modes share one API contract.

## Degraded mode

The scientific stack (torch, transformers, structRFM, BPfold, ViennaRNA) is
optional. `build_engine()` tries to construct `InferenceEngine` and falls back to
`UnavailableEngine`, which:

* answers `/health` with `"status": "degraded"`, `"model_files_present": false` and the
  concrete reason,
* keeps every non-inference route working (parsing, jobs listing, comparison,
  numbering, exports, the whole UI),
* returns an explicit runtime error for analysis requests instead of pretending
  to compute.

This is deliberate: a fresh clone must start, serve the interface and tell the
truth about what is installed.

## Configuration

Every path comes from a config file or an environment variable. There is no
absolute path, username, distribution name or token in the source. See
`docs/PARAMETERS.md` and `config.example.json`.

## Security notes

* The service binds `127.0.0.1` by default and only accepts JSON bodies up to
  2 MB with `Content-Type: application/json` and finite numbers.
* `TRNA_TOKEN` is optional in standalone mode. When set, `/api/*` and
  `/health` require the `X-RNA-Token` header; static assets stay readable.
* In DSH mode a 32-byte token is generated per launch and passed over stdin, and
  the host additionally applies the DSH connection fence
  (`ctx.connection.requestRejection`).
* Responses are never cached, and static responses carry a Content-Security
  Policy. `'wasm-unsafe-eval` is only added for `tertiary.html` when Mol* is
  configured.
* Job, record and sample identifiers are validated before they reach the file
  system; no path separator is accepted in an id.

## Extension points

* New analysis output: add a field in `trna_infer.analyze()` and surface it in
  `web/trna.js`; the export bundle follows the job store.
* New tool: add a route in both `server/app.py` and `dsh/index.js` (the DSH
  host keeps an explicit allow-list).
* Third-party 3D viewer: point `molstarDir` at a local Mol* build; nothing is
  bundled.
