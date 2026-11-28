# Reproduction workflow flowchart

One-page map of everything done to reproduce Huisman et al. (eLife 2022) in this repo, in order,
coding and non-coding steps, including the first attempt that went wrong and how it was diagnosed.

| File | What it is |
|---|---|
| `reproduction-flow-overview.png` | High-resolution (5200 px wide) overview, 21 numbered steps. Start here. |
| `reproduction-flow-overview.svg` | Same chart, editable (Inkscape, Figma, draw.io). Each step is a group with id `step-NN`. |
| `reproduction-flow-overview.mmd` | Mermaid version of the overview (renders as a tall, narrow chart at mermaid.live). |
| `reproduction-flow-detail-counting-enrichment.svg` / `.png` | One detail page: raw reads to hit calls (steps 6 to 10 and 19). |
| `build_flowchart.py`, `render.sh` | Regenerate the SVGs (stdlib Python) and render a PNG with headless Chrome. |

All numbers come from `README.md`, `results/comparison.md` and `data/runs.tsv`. The 14-binder / 2-non-binder check
(step 12) and some of the diagnosis numbers (step 16) were ad-hoc analyses whose results are recorded in the main
README, not committed scripts; the chart says so.
