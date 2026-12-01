# LatticeArena

LatticeArena collects research problems in lattice gauge theory and turns them
into well-defined optimization tasks for AI agents. Each task isolates a physical
or computational objective, specifies what an agent may change, and evaluates
proposals through a fixed, reproducible measurement and scoring procedure.

The goal is to test frontier models' ability to do research: identify useful
structure, propose an optimization, and demonstrate an improvement over strong
existing methods. A new state-of-the-art solution to one of these problems could
support a research paper. Beating a local baseline alone does not establish a
literature-wide SOTA result or a publishable discovery; those claims require
appropriate comparisons, uncertainty estimates, and independent validation.

Each task should define:

- The scientific background, target observable, and fixed problem parameters.
- The agent's search space and submission interface.
- A trusted evaluation pipeline, data protocol, and computational budget.
- A score with interpretable components, reference methods, and failure rules.

## First task: pion sink projection

[Pion projection](doc/pion_projection.md) asks an agent to design the spatial
shape and weights of a smeared pion sink on a pure-gauge ensemble, with a point
source fixed at the spacetime origin. The objective combines high signal-to-noise
with small excited-state contamination. Gauge-covariant, gauge-dependent sink
designs are allowed; inversion, contraction, and scoring belong to the evaluator.

The initial dataset is the local, unfixed `16^3 x 16` ensemble. The
[executable pilot](tasks/pion_projection/README.md) implements measurement,
propagator caching, baseline search, frozen kernel submissions, and statistical
evaluation. The [first agent experiment](doc/pion_projection_results.md) evaluates
a signed multiscale sink on 15 configurations held out from 30 development
configurations. It improves the provisional loss point estimate, but reference
checks fail and the comparison remains statistically inconclusive: no official
scores or SOTA claims are issued.

See [environment setup and verification](doc/environment.md) for the project
`.venv`, local QUDA/MPI requirements, and the single-configuration smoke test.

## Agent search and machine examples

The default agent search proposes the geometry and weights of spatial transport paths.
Each new operator is contracted with the cached quark propagators to measure its
pion two-point function. Development measurements guide subsequent proposals, and
the selected operator can be compared with all three frozen baselines on validation. See
the [equal-budget feedback comparison](tasks/pion_projection/README.md#measuring-an-agents-use-of-feedback),
the [agent commands](tasks/pion_projection/README.md#llm-search-and-report) and
[results from the RTX 3060 and Kunshan DCU pilots](examples/README.md).
The [ranking stability study](doc/pion_ranking_stability.md) replays both runs
across reference windows and checks the scoring rule on known spectra.
Working measurements, caches and run reports belong in ignored output directories.

## Archived implementation

An earlier version of this README pointed to a `legacy` branch for the previous
implementation. As checked on 2026-12-01, that branch is not published on the
configured upstream, so `git switch legacy` is not available from this checkout.
A separate public [`codex/pion-framework` development branch](https://github.com/Greyyy-HJC/LatticeArena/tree/codex/pion-framework)
contains the standalone agent/evaluation interface and two pilot reports. Its
recursive tree at commit `9e70b801e4793488103e7f16dbe5ec310319dc9d` contains
software, documentation, plots and summaries, but no files with common raw-data
suffixes (`.pt`, `.h5`, `.hdf5`, `.npz`, `.npy`, `.nc`, `.bin`, `.dat`, `.tar`,
`.zip`). It is not a replacement raw-measurement archive. The historical archive
may exist elsewhere; no direct raw-data download link is currently documented.
