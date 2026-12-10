# Jump2LetGo

Optimal input transcription at contact detachment (a foot lifts off, a
hand releases an object), demonstrated on a curling task and a
one-legged hopper.

**Key idea:** do not impose the detachment condition `λN(x,u) = 0` on the
discretized input. Impose only the sign of the contact force on both
sides of the event. The optimal input can then jump through the force's
zero, which restores the expected convergence order and needs fewer
solver iterations.

## Recipe

1. **One phase per contact mode**, each with its own inputs and a free
   duration, so the input can jump between phases (`u⁻ ≠ u⁺`).
2. **Keep kinematic events** (contact closes, gap `= 0`) as equality
   constraints.
3. **Drop the kinetic event** (detachment, `λN(x,u) = 0`). Evaluating it
   with the last input of the contact phase ("common input") makes the
   input left-continuous and is suboptimal: first-order convergence only.
4. **Impose only the force-sign conditions** at the detachment state `x_N`:

   ```
   λN(x_N, u⁻)  ≥  0  ≥  λN(x_N, u⁺)
   ```

   with `u⁻` the last input of the contact phase and `u⁺` the first input
   of the next one. No extra variable, no equality.
5. **Solve the NLP.** The detachment time follows from optimality.
6. **Reconstruct the event input `û` afterwards.** `λN = a(x) + B_λ(x) u`
   is affine in `u` and changes sign between `u⁻` and `u⁺`, so a `û` with
   `λN(x_N, û) = 0` exists, e.g. `û = −B_λ⁺ a`. The input takes three
   values at detachment, `u⁻ ≠ û ≠ u⁺`, and the contact force drops
   to zero discontinuously.

Result: cost convergence of order 2 (piecewise-constant inputs, PC) and
4 (piecewise-quadratic inputs, PQ) instead of 1.

In code ([`direct/nlpSolve.m`](direct/nlpSolve.m)):

```matlab
if strcmp(variant,'shared')                    % common input (standard)
    opti.subject_to(ev.fun(xT,uR{j}) == 0);
else                                           % event input (recipe)
    opti.subject_to(ev.adm(xT,uR{j}) >= 0);    % pushes until detachment
end
opti.subject_to(ev.adm(xT,uL{j+1}) <= 0);      % separates afterwards
```

## Requirements

- MATLAB (tested with R2023a), Symbolic Math Toolbox (first run only)
- [CasADi](https://web.casadi.org/get/) with IPOPT (tested with 3.6.3),
  unpacked into `casadi/` here or on the MATLAB path

## Usage

| Script    | What it shows | Time |
|-----------|---------------|------|
| `figure2` | optimal inputs and contact force of both examples (curling N = 5, hopper N = 10) | ~1 min |
| `figure3` | cost convergence and solver speed-up vs. N | seconds |
| `curling` / `hopper` | one example, with animation | ~1 min |

`figure3` uses `results/results.mat` if present, otherwise the shipped
`data/results_reference.mat`. To recompute it, run `studies/run_curl` and
`studies/run_hop` (long). Colors: blue = common input, orange = event
input; light = PC, dark = PQ; red circles = `û`.

Single solve:

```matlab
setupPaths();
[ocp, guess] = ocpHop(hopParams());
sol = nlpSolve(ocp, 40, 'hs', 'event', guess);   % 'zoh'/'hs', 'shared'/'event'
[sol.uR{2} sol.uh{2} sol.uL{3}]                  % u-, û, u+ at liftoff
```

## Layout

- `direct/` – transcription (`nlpSolve`)
- `indirect/` – exact solution of linear multiphase problems
- `examples/curl/`, `examples/hopper/` – models and problems
- `plotting/` – figures and animations
- `studies/` – convergence studies → `results/`
- `pgfplots/` – export of the figure data as tables

## License

BSD 3-Clause, see `LICENSE`.
