# AFSSH_diabatic

Augmented fewest-switches surface hopping (A-FSSH) for a two-state model, propagated in the **diabatic basis** with a simple **ad hoc (stochastic) decoherence** step.

The code simulates nonadiabatic population transfer between two diabatic states coupled to a single classical reaction coordinate. That coordinate is in contact with a Langevin bath at fixed temperature. It runs an ensemble of independent trajectories and writes out the ensemble-averaged state populations and energy as a function of time.

## Model

Two diabatic states share one harmonic coordinate `x` of frequency `ω_B` and mass `m` (1836 a.u., about one proton mass). The states are displaced in opposite directions:

```
H11(x) = ½ m ω_B² x² + g x
H22(x) = ½ m ω_B² x² − g x + ε
H12    = V
```

## Repository contents

| File | Description |
|---|---|
| `fssh.f90` | Fortran module `fssh` with all the routines: input reading (`setup`), trajectory loop (`main`), Hamiltonian, propagators, hopping, decoherence and output |
| `AFSSH.inp` | Example input file (read from the working directory) |

## Output

| File | Contents |
|---|---|
| `pop.out` | Ensemble averages every 1000 steps. Columns: time (fs), amplitude populations `|c_i|²` for each state, active-surface populations for each state, average total energy (J) |
| `cnts.out` | `Vc` (cm⁻¹), number of frustrated hops, number of decoherence collapses |
| `output` | Per-trajectory log: time (fs), energy, norm of `c`, temperature, active state |
| `output_qm` | Per-trajectory: time (fs), `|c_1|²`, `|c_2|²`, and the phases of `c_1` and `c_2` (degrees) |
| `output_cl`, `output_hop`, `output_overlap`, `output_dec` | Opened for classical, hopping, overlap and decoherence diagnostics |


If you use this code, please cite the original A-FSSH papers:

- J. E. Subotnik and N. Shenvi, *J. Chem. Phys.* **134**, 024105 (2011).
- B. R. Landry and J. E. Subotnik, *J. Chem. Phys.* **137**, 22A513 (2012).
- J. C. Tully, *J. Chem. Phys.* **93**, 1061 (1990).
