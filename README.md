# Prime-Dimension WH-SIC Multiplicative Stabilizer Classification (k<=5 & k=6 Elimination of 15,719/15,727 Units)

**Author:** Zining Li (`Independent Researcher`, GitHub: `@kingsgold`)  
**Target Repository:** <https://github.com/kingsgold/sic-povm-prime-stabilizer-bounds>  
**Release:** `v1.0.0` (`2026-12-31`)  
**License:** MIT (code) / CC-BY-4.0 (documentation and certificates)  

## Summary of Verified Results

Under standard prime-dimension Weyl-Heisenberg SIC-POVM definitions with coordinate-multiplication permutations and projective stabilizers, `r08_codex` proves that outside `{2, 3, 5, 7, 13, 19}`, exponent `k = 6` leaves only **8 unresolved prime dimensions** in the fixed-vector branch: `{31, 43, 67, 79, 103, 127, 139, 223}`. Across non-trivial character orders, `14,017 / 14,018` cells outside the table are eliminated (only `(p, d) = (19, 3)` remains inside the table).

## Honest Scope & Open Boundaries

The 8 fixed prime dimensions are unresolved exceptions (no positive fiducial claimed); the uniform lower bound outside the table remains k >= 6 (not 8).

## Hygiene & Cold-Audit Record

- Packaged clean source/certificate files: `18` (388,390 bytes uncompressed; `1` `.lean` files scanned).
- Privacy/internal-path hits: `0` | Compiled binary hits: `0` | Forbidden Lean token hits (`sorry`/`admit`/`native_decide`/`axiom`): `0`.
- Local standalone check on staged bundle: `SYNTAX_AND_JSON_PASS` (`py_checked=6 err=0, json_checked=0 err=0; upstream cold audit receipts all_passed=True.`).
- Lean 4.36.0 / 4.37.1 proofs were previously cold-checked with `lean --trust=0` / `leanchecker -v` in isolated single-core verification runs.

## Reproduction

Inspect the per-round subdirectories included here and run their included verification scripts (Python 3 / C++17 / Lean 4.36.0+ as applicable). No proprietary datasets, internal paths, pre-built binaries, or external API keys are required.
