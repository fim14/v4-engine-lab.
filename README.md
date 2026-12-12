# V4 Engine Lab: Open-System Piston-Cylinders (AME 310)

Interactive Streamlit simulation of a V4 spark-ignition engine in which every cylinder is an **open-system piston-cylinder**:
mass enters and leaves through the intake and exhaust valves while the piston moves and combustion adds energy.

## What it shows
- Gauges for engine speed, indicated power, torque and efficiency
- Moving end view of both crank pins (pistons, rods, valves, gas temperature, spark flash)
- Live plots: cylinder pressure, gas temperature, trapped mass, and the cylinder-1 P-V loop against the ideal closed Otto cycle
- First-law energy balance for any cylinder (Qcomb, Qwall, inflow, outflow, boundary work, dU, residual)
- Three engineering missions (power, efficiency, cylinder cut-out)

## Run locally
```
pip install -r requirements.txt
python -m streamlit run app.py
```

## Governing equations (per cylinder)
dm/dt = sum(mdot_in) - sum(mdot_out);  dU/dt = Qcomb - Qwall + sum(mdot_in h_in) - sum(mdot_out h) - P dV/dt;  P = mRT/V

## Validation
`python validation/run_validation.py` reproduces the mass and energy conservation checks, the isentropic-compression test, the
time-step convergence study, and the six investigations used in the report.

## Files
| File | Purpose |
|---|---|
| `app.py` | Thermodynamic model, V4 layout, Streamlit interface and animation |
| `validation/run_validation.py` | Validation and investigations |
| `.streamlit/config.toml` | Dark theme (optional) |
| `docs/screenshots/` | Interface and mission screenshots |

## Deploy on Streamlit Community Cloud
Push this folder to a public GitHub repository, go to share.streamlit.io, choose **New app**, select the repository and set the
main file to `app.py`.
