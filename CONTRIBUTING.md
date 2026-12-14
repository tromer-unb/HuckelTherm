# Contributing

Please open an issue before substantial changes. Include exact version, operating system, Python and solver versions, input geometry (if shareable), model ID, meshes, displacement sizes, backend, resource allocation, report.json, and expected/observed behavior.

- main: reviewed release-candidate snapshots; never rewrite history.
- develop: integration for next release.
- feature/<topic> or fix/<topic>: short-lived branches; open a PR against develop.
- release/<version>: documentation, packaging, and validation review before merging to main and tagging.

All checks are local or on authorized research computing resources. This repository deliberately has no GitHub Actions workflows. Never upload raw multi-GB IFCs, personal cluster paths, credentials or unpublished third-party data. Cite sources and keep benchmarks comparable. Parameter changes require a new version, new compatible overlap tables, scientific rationale and independent validation; do not modify frozen hashes to bypass checks. Record failures as well as successes. See the [local check instructions](tests/README.md).

