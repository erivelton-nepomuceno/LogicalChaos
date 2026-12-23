# Submitting a chaotic system

## The easy way (no git needed)
Open a **[Submit a chaotic system](../../issues/new?template=submit-system.yml)** issue and paste your
equations, e.g. `dx/dt = -y - z` or `x[n+1] = 1 - 1.4*x[n]^2 + y[n]`, with parameter values.
That's all. The bot encodes the system in logic gates with our default scheme (32-bit fixed point,
fraction bits fitted to the attractor, forward Euler with dt = 2^-7 for flows), evaluates it, comments
the results and opens a pull request for a maintainer to approve. You may optionally set the initial
condition, word length, fraction bits or dt, or paste your own netlist.

## The full way (pull request)

1. **Fork** this repository.
2. Create `submissions/<id>/system.yaml` from `submissions/TEMPLATE.yaml`.
   Optionally add a netlist (`net.v` or `net.blif`) and FPGA results under the same folder.
3. Check it locally:
   ```bash
   pip install pyyaml
   python scripts/evaluate.py submissions/<id>
   ```
4. Open a **pull request**. The *Evaluate submission* workflow runs and comments with the results
   and labels the PR `evaluation-passed` or `evaluation-failed`.
5. **Moderation.** A maintainer reviews the PR (novelty, reference, sensible parameters, no duplicate
   of an existing entry) and merges it, or asks for changes.
6. On merge, *Publish leaderboard* rebuilds the site and your system appears on the dashboard.

Not comfortable with pull requests? Open a **Propose a chaotic system** issue instead.

## What the evaluator checks
| Check | Rule |
|---|---|
| Schema | required fields; equations parsed with a whitelist (no function calls except `abs`, `min`, `max`) |
| Bounded | the float orbit stays within `bound` for `test_steps` steps |
| Lyapunov | largest exponent (Benettin) > 0.001 per unit time |
| Bit-flip | in the n-bit fixed-point model, flipping one low bit of x0 grows to 0.1 separation |
| Gates | estimate: adder 5n, n×n multiplier 6n², constant multiply as CSD shift-and-add, abs n, min/max 7n |

## Moderation guidelines (maintainers)
- Reject duplicates unless the new entry lowers the gate count or adds measured hardware data.
- Parameters must sit in a documented chaotic regime (cite it).
- Keep PRs confined to `submissions/`; workflow or script changes come only from maintainers.
