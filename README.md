# Mesh-derived Magnetic Equivalent Circuit (MEC) for PM machines

A MATLAB/Octave library that builds a **magnetic equivalent circuit directly
from a FEMM finite-element mesh**, then solves it for any rotor position and
three-phase current. Every triangle becomes a network node and every shared
edge a reluctance. The result keeps the speed and path-by-path transparency
of a magnetic circuit, with the geometric resolution of the finite-element
model, and without hand-chosen flux paths.

<p align="center">
  <img src="docs/figures/mec_network_toothtip.png" width="48%" alt="MEC network near a tooth tip and the air gap">
  <img src="docs/figures/mec_network_flux.png" width="48%" alt="Branch flux density at a loaded operating point">
</p>
<p align="center"><em>Left: the network near a tooth tip. Nodes sit at triangle circumcentres, black lines are branches, red lines are rotor–stator gap links.
Right: flux density per branch at a loaded operating point.</em></p>

---

## Why

| | Lumped MEC | Finite elements (FEMM) | **Mesh-derived MEC** |
|---|---|---|---|
| Flux paths | chosen by hand | resolved by the mesh | resolved by the mesh |
| Leakage, fringing, local saturation | guessed or fitted | computed | computed |
| Cost per operating point | very low | full field solve | one sparse SPD solve per nonlinear iteration |
| Rotor motion | re-derive the circuit | remesh or air-gap element | rebuild only the gap links |
| Output | path fluxes and MMFs | nodal vector potential | path fluxes and MMFs, plus B, A<sub>z</sub>, torque, flux linkage |

The network is built so that it is mathematically consistent with FEMM's own
discretisation:

- **Consistent:** it reproduces uniform fields exactly, because nodes sit at triangle circumcentres.
- **Dual to FEMM:** it uses the same discrete Hodge star (cotangent weights) as FEMM's P1 vector-potential formulation.
- **Conservative:** flux balances exactly in every cell, and Ampère's law holds exactly on every loop, including loops around the periodic sector.
- **Symmetric under motion:** rotating the rotor by one sector reproduces the original solution exactly.

The full derivation is in [`docs/mec_theory.pdf`](docs/mec_theory.pdf).

## Results on the included motor

A 20-pole, 12-slot surface-PM machine, modelled as a 180° sector with
63,262 triangles. Results are compared with the supplied FEMM no-load solution:

| Quantity | MEC vs FEMM |
|---|---|
| Flux density, area-weighted vector RMS error | 4.0 % |
| Stator vector potential A<sub>z</sub>, RMS error | 0.55 % |
| Phase flux linkage | within 0.4 % |
| No-load air-gap torque (Arkkio), same cells | 0.199 N·m vs 0.275 N·m |
| Nonlinear solve | converged in 22 iterations, about 3 s in Octave |

Internal checks that run in the test script:

- **Sector rotation:** rotating by 180° reproduces 0°.
- **Ampère's law:** the winding-source circulation around the sector is about 1e-14 A-turns.
- **Torque:** the Maxwell-stress torque matches the co-energy derivative.
- **dq frame:** torque peaks on the q-axis with the computed θ₀.

> **Not yet verified against FEMM:** loaded operating points and the
> torque–angle curve. At no load the MEC predicts a cogging torque of
> roughly ±30 N·m per metre of stack with a 6° period. Run the FEMM reference
> sweep (below) to confirm it.

## Repository layout

```
mesh-mec/
├── setup_mec.m                     adds matlab/ to the path
├── matlab/                         the library
│   ├── extract_mesh_mec.m            FEMM .fem/.ans -> dual network
│   ├── prepare_mec_operating_point.m rotor angle, currents, dq frame -> network sources
│   ├── solve_mesh_mec.m              nonlinear solve, B, A_z, flux linkage, torque
│   ├── run_mec_angle_sweep.m         torque/flux-linkage sweep over rotor angle
│   ├── plot_mec_network.m            plot the circuit (nodes, branches, links, flux)
│   ├── compare_mec_femm*.m           comparisons with FEMM (.ans file, sweep CSVs)
│   └── mec_*.m                       shared building blocks
├── examples/motor/                 example machine
│   ├── motor.fem, motor.ans          FEMM model and no-load solution
│   ├── test_three_phase_mec.m        validation, checks, loaded point, dq sweep
│   ├── demo_plot_mec_network.m       four network plots
│   └── femm_reference_sweep.lua      FEMM 4.2 reference sweep
└── docs/
    ├── mec_theory.tex / .pdf         theory of the method (LaTeX)
    ├── implementation_notes.txt      what was changed and why, open points
    ├── figures/                      figures used in the docs
    └── scripts/                      export + Python script for the doc figures
```

## Requirements

- **MATLAB** R2016b or newer, or **GNU Octave** 8.x. No toolboxes are needed.
- *Optional:* **FEMM 4.2** for the reference sweep (Windows, or Wine).
- *Optional:* Python 3 with matplotlib, to regenerate the doc figures; and a LaTeX installation to build the theory document.

## Quick start

```matlab
cd examples/motor
test_three_phase_mec        % about 1 minute: validation, checks, dq sweep
demo_plot_mec_network       % network plots, saved as PNG
```

To use the library from your own scripts:

```matlab
run('path/to/mesh-mec/setup_mec.m')

mec = extract_mesh_mec('motor.fem', 'motor.ans');            % build the network once

% One operating point: rotor angle, dq current, real turn count
cmd = struct('rotorAngle_deg', 2, 'id_A', 0, 'iq_A', 5, ...
             'theta0_deg', 'auto', 'windingTurnsScale', 100);
[mecOp, info] = prepare_mec_operating_point(mec, cmd);
sol = solve_mesh_mec(mecOp);

sol.torqueNm                 % full-machine torque (Arkkio)
sol.fluxLinkageCircuit_Wb    % per circuit, per sector
sol.cellBxy_T                % B in every triangle

% Torque-angle sweep with CSV output
sweep = run_mec_angle_sweep(mec, 0:0.5:18, cmd, struct('csvFile', 'sweep.csv'));

% Look at the circuit
plot_mec_network(mecOp, sol, struct('box', [50 64 8 22], 'colorBy', 'flux'));
```

Key options:

| Where | Option | Meaning |
|---|---|---|
| `extract_mesh_mec` | `dualPoint` | `'circumcenter'` (default) or `'centroid'` |
| | `stackLengthOverride_m` | real stack length (the FEMM files say 1 m) |
| | `gapTangentialLinks` | add tangential air strips in the periodic air-gap layer (default off) |
| `prepare_mec_operating_point` | `theta0_deg` | `'auto'` aligns the dq frame with the rotor (−30° for this motor) |
| | `windingTurnsScale` | turns per FEMM block-label turn (the FEMM model has 1) |
| `solve_mesh_mec` | `nonlinearMethod` | `'newton'` (default) or `'picard'` |
| | `initialCellBown_T` | warm start (done automatically in sweeps) |

## Comparing with FEMM

1. Run `test_three_phase_mec` once. Besides the MEC results, it writes
   `femm_operating_point.lua` with the same currents, θ₀, turns and angles.
2. In FEMM 4.2, run `femm_reference_sweep.lua` from `examples/motor`.
   It writes `femm_reference_torque.csv` and `femm_reference_gapB.csv`.
3. Run `test_three_phase_mec` again. It compares torque, flux linkage and the
   air-gap B<sub>r</sub>/B<sub>t</sub> waveforms automatically.

## How it works, in one paragraph

The magnetic scalar potential ψ lives on triangle circumcentres. Each shared
edge is a pair of half paths in series, `R = (h_a/μ_a + h_b/μ_b)/(μ0·|e|·L)`
with `h = |e|·cot(θ)/2`, and magnets enter as Thévenin MMFs over the same
half paths. Coil currents enter through a reduced scalar potential: area-weighted
line-current filaments, with periodic image copies so that Ampère's law
holds around the sector. The rotor rotates rigidly; only the radial links
across FEMM's periodic air gap are rebuilt for each angle. Saturated iron is
linearised per cell (differential permeability plus an equivalent remanence)
and iterated to convergence. B is recovered exactly from edge fluxes,
A<sub>z</sub> as their stream function (giving flux linkage), and torque from
Arkkio's area-averaged Maxwell stress. See [`docs/mec_theory.pdf`](docs/mec_theory.pdf).

## Limitations

- **Air-gap layer:** the 0.27 mm periodic air-gap layer is bridged by
  radial links, which approximate FEMM's analytic air-gap element locally.
- **In-between angles:** rotor angles that are not multiples of the ring
  pitch (0.08° here) use linear permeance interpolation.
- **Model type:** the code handles planar models with periodic sectors
  (FEMM boundary type 4); antiperiodic sectors are not implemented.
  `extract_mesh_mec` currently assumes a 180° sector.
- **Octave saving:** Octave cannot save the `containers.Map` inside `mec`;
  the test then saves the other results.

## Building the documentation

```bash
cd docs
latexmk -pdf mec_theory.tex
```

To regenerate the network figures, run `docs/scripts/export_mec_network.m`
in MATLAB/Octave, then `python docs/scripts/plot_network.py`.
