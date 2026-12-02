# Examples

These two records are the **only** bundled sequences. They are a public,
textbook-level tRNA alignment demonstration. They contain no research
information, no unpublished data and no experimental results.

## Files

| File | What it is |
| --- | --- |
| `wt-tRNA-Lys-UUU.json` | Wild-type *E. coli* tRNA-Lys, 76 nt, anticodon UUU at positions 34-36 |
| `ochre-suppressor-UUA.json` | The same sequence with anticodon position 36 U -> A, so the anticodon reads UUA (ochre/UAA suppressor) |

The wild-type sequence comes from the public ENA entry
`ANLY01000046.1:49532..49607`, annotated there as tRNA-Lys:

```
GGGUCGUUAGCUCAGUUGGUAGAGCAGUUGACUUUUAAUCAAUUGGUCGCAGGUUCGAAUCCUGCACGACCCACCA
```

The suppressor differs at exactly one position (anticodon position 36, U -> A).
That single anticodon change is the classic ochre suppressor construction
described in the supN / supE suppressor literature; the sequence itself is
public and textbook, not a research finding. Both records use `cca_mode:
"as_is"` so the 76 annotated nucleotides are analysed exactly as annotated.

## Using them

In the browser UI, click **load example** - it loads exactly this pair (the wild
type as reference, the suppressor as the mutant).

From the HTTP API:

```bash
curl -s http://127.0.0.1:8765/api/jobs \
  -H 'Content-Type: application/json' \
  -d '{
    "project": "demo",
    "text": ">ecoli-tRNA-Lys-UUU\nGGGUCGUUAGCUCAGUUGGUAGAGCAGUUGACUUUUAAUCAAUUGGUCGCAGGUUCGAAUCCUGCACGACCCACCA\n>ecoli-tRNA-Lys-ochre\nGGGUCGUUAGCUCAGUUGGUAGAGCAGUUGACUUUAAAUCAAUUGGUCGCAGGUUCGAAUCCUGCACGACCCACCA\n",
    "format": "fasta",
    "input_options": {"cca_mode": "as_is"},
    "options": {"device": "cpu"}
  }'
```

If the structRFM checkpoints are absent the request returns a clear error and
`/health` stays `degraded`; the same records can still be parsed, compared and
exported by the comparison tools.

## Licensing note

Both sequences are public reference material (ENA entry plus textbook suppressor
constructions). If you add your own sequences, that is your data and your
responsibility - this repository ships nothing else.
