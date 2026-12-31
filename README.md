# Sixth-power multipliers of Weyl-Heisenberg SIC fiducials in prime dimension

Zining Li, Independent Researcher

For primes `p > 19` with `p = 7 mod 12`, consider the action of the sixth powers on a fiducial line by coordinate permutations. The calculation excludes every nontrivial character through `p = 117769`. In the fixed space it excludes all but eight primes through `p = 69103`:

    31 43 67 79 103 127 139 223

The eight cases remain undecided. The calculation gives no test for larger primes and does not decide general SIC existence.

## Recompute the tables

Use a writable directory on a POSIX system, Python 3.10 or later with its standard library, GNU g++ with C++17 support, and Lean **4.36.0** with `leanchecker` from the same distribution. The `lean-toolchain` file specifies the exact version. Install it before running; the replay needs no network. From the extracted directory, with that toolchain active in Elan, run:

```sh
LEAN_BIN=$(dirname "$(elan which lean)")
env -i PATH="$LEAN_BIN:/usr/bin:/bin" OMP_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -IB verify_all.py
```

If you installed Lean without Elan, set `LEAN_BIN` to the directory containing `lean` and `leanchecker`. Adjust the system executable path if your compiler lives elsewhere. The command returns zero only on success. Read the last line as JSON. It includes `all_passed`, rank totals, the two Fourier minors, the six nullities per lift, and the exit status and rejection reason for each negative control. The program builds and runs each step in sequence using a new working directory.

| Character | Cases | Leading coefficients | Direct values | Lifted equations | Excluded | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| Nontrivial | 14,017 | 13,997 | 16 | 4 | 14,017 | 0 |
| Trivial | 1,710 | 1,696 | 6 | 0 | 1,702 | 8 |

Each case counts a prime and a character order. A lift uses six weight matrices. The 24 direct tests include two fixed cases with rank 65 out of 67; they do not count as exclusions. A modular rank below the target gives no upper bound on the complex rank.

## How to inspect the calculation

- `fast.cpp` uses the normalized convolutions. `raw.cpp` enumerates sorted pairs and sums the binomial coefficients before normalization. Both regenerate the complete list of cases.
- `direct.py` and `values.cpp` evaluate the original columns at split primes. `compare.py` checks eight small matrices against the leading coefficients in `blocks.py`. `reference.py` supplies row reduction.
- `cases.txt` lists prime, order, split prime and the two degrees for each lift. `lift.cpp` forms dense rows. `rebuild.cpp` generates ordered products and reduces rows as it goes. `validate.py` checks the two zero-pairing directions at 31 and 43. It also checks domain coverage, dimensions and all ranks against the second calculation.
- `verify_all.py` starts a separate process for each of 13 corruptions, checks for exit 1 with the required diagnostic, then rechecks the unaltered data. No saved ranks enter the calculation.

`Carry.lean` imports only `Init`. The driver compiles it with `lean --trust=0 -j1`, checks the dependency report of all eight named theorems against the standard three axioms, and runs `leanchecker --fresh -v Carry`. The lemmas concern positive residues, the two coefficient windows, row ordering and pair representatives. The paper gives the Fourier and rank arguments. Lean does not verify the C++ or Python programs.

The MIT license covers this verification code.
