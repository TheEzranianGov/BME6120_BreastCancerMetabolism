# Agentic AI session TA

Template repository for the BME 6120 Project 4 agentic AI session.

**Homework assignment (due Dec 8, 2026):** [docs/homework-before-session-2.md](docs/homework-before-session-2.md)

Opening a GitHub Codespace from this repo builds the dev container defined in
[`.devcontainer/devcontainer.json`](.devcontainer/devcontainer.json), so every student gets the
same environment:

- Python 3.12, with numpy, pandas, scipy, matplotlib, seaborn, statsmodels, scikit-learn and
  ipykernel (versions pinned in [`requirements.txt`](requirements.txt))
- Node.js
- Claude Code (`claude`)
- GitHub Copilot CLI (`copilot`)
- OpenAI Codex CLI (`codex`)
- Google Antigravity CLI (`agy`)

## Open a codespace

Click **Use this template → Create a new repository** to make your own copy. Then, in your copy,
click **Code → Codespaces → Create codespace on main**. Do not open a codespace on this repository
itself: you cannot push to it.

## Wu 2021 preliminary analysis

The preliminary metabolic and spatial re-analysis of Wu et al. is in
[`scripts/wu2021_prelim_metabolic_spatial.py`](scripts/wu2021_prelim_metabolic_spatial.py).
Its input data are downloaded to the ignored
`data/paper5-wu2021/preliminary_metabolic_spatial/` directory, and outputs go to
`results/wu2021_preliminary_metabolic_spatial/`. Run it with:

```bash
python scripts/wu2021_prelim_metabolic_spatial.py
```

The preliminary result suggests hypoxia tracks EMT and OXPHOS tracks proliferation
within 19 scRNA-seq tumours and 6 Visium sections. The included tables and figure are
from the prior analysis run; the standalone pipeline has not yet been verified
end-to-end from this repository.

The [walkthrough](docs/analysis_walkthrough.md) records the analysis cells and outputs;
an [HTML copy](docs/analysis_walkthrough.html) is available for offline viewing. Additional
planning is in [`docs/Wu2021_extension_ideation_report.md`](docs/Wu2021_extension_ideation_report.md),
with supporting literature reviews in [`docs/literature/`](docs/literature/).

The six-page synthesis is available as
[`reports/wu2021_final_report.pdf`](reports/wu2021_final_report.pdf), with its standalone
figure at [`reports/wu2021_final_figure.png`](reports/wu2021_final_figure.png). Rebuild
the report and its spatial-tile sensitivity table from the saved analysis outputs with:

```bash
python scripts/render_wu2021_final_report.py
```

This rendering step does not rerun the original analysis pipeline.

## Status

Draft. The dev container was test-built on Nov 16, 2026, and all four agent CLIs installed.
`requirements.txt` was added on Nov 18 and test-installed on Python 3.12. Still to add: R.
