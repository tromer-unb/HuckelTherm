# Local checks (opt-in)

No automated GitHub workflow is configured. Run these only on your own machine or authorized cluster after installing the package. The new smoke script is a lightweight local check, not a claim of a newly executed test.

```bash
python tests/smoke.py
```

Full BTE smoke: see README. Compare q15 at 300 K to benchmarks/installed_graphene_bte.json with reasonable tolerance; inspect collision validity and harmonic gates. Numerical differences can depend on BLAS, libraries and hardware. Do not run full BTE by default as part of CI.

