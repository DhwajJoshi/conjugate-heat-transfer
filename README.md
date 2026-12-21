# Conjugate Heat Transfer in a Regeneratively Cooled Channel

**How do you keep a rocket engine wall cool, and what does it cost in pumping power?**
A verified and validated ANSYS Fluent study of a copper wall heated at 3 MW/m² and cooled by water or kerosene, with smooth and ribbed channels.

📄 **[Read the full report (PDF)](Documentation/CHT_Technical_Report.pdf)**

![Flow, turbulence and temperature around three rib shapes](Results/Figures/rib_fields.png)

## Key results

| Question | Finding |
|---|---|
| Is the model accurate? | Nusselt number within **7%** of the Gnielinski correlation in all ten cases. Friction within about **5%** of Dean's correlation where flow fields were saved. |
| Is it grid-independent? | Fine-grid GCI of **0.05%** on wall temperature and **0.42%** on pressure drop |
| Does faster flow help? | 10 → 15 m/s cools the wall by **20–21 K** (water) for **3×** the pumping power |
| Do ribs help? | Coolant-side heat transfer rises by about **60%**, with a net gain of **8–18%** at equal pumping power |
| Which rib is best? | Square and pentagonal tie (η ≈ 1.18). Triangular is worst (η = 1.08). |

## What I did

- Built 2-D conjugate models that solve conduction in copper and turbulent convection in the coolant together (SST k–ω, wall-resolved mesh)
- Ran 10 smooth-channel cases over two velocities, three passage heights and two coolants, plus three periodic rib shapes
- Verified the solution with energy balances, a three-mesh grid study and y⁺ checks
- Validated heat transfer and friction against independent correlations
- Wrote Python tools that check the results and read Fluent's HDF5 files directly

**Tools:** ANSYS Fluent 26.1 · ANSYS Meshing · Python (NumPy, h5py) · LaTeX

![Validation against correlations](Results/Figures/validation.png)

![Rib performance](Results/Figures/rib_performance.png)

## Repository layout

```
Documentation/     Full report (PDF) and its LaTeX source
Flat Pipe Study/   Cases 01–10 and the grid convergence study
Ribbed Cases/      Square, triangular and pentagonal ribs
Results/           Result tables (CSV) and figures
Analysis/          Python checks
```

Each case folder has `fluent_report.pdf`, Fluent's own record of the mesh, settings, residuals and results. Where the final solution was saved, the folder also has `solution.cas.h5` and `solution.dat.h5`, which open in Fluent 2026 R1. Cases 01, 03, 06 and 09 have the report only, and the medium grid has the solution only.

## Check it yourself

```bash
pip install h5py numpy
python Analysis/correlation_check.py   # energy balance and correlations
python Analysis/solution_check.py      # solution files against reported values
```

## Limitations

- Two-dimensional, single-phase and constant-property. Kerosene wall temperatures are for comparison only.
- Case 03 is kept to show where the model stops being physical (report, section 5.2).
- Validated against correlations, not an experiment. The rib meshes have not been refined.

## Author

**Dhwaj Joshi**
