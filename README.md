# AME 310 Virtual Thermodynamics Lab: V4 Engine (Open-System Piston-Cylinders)

A Streamlit simulation of a four-cylinder V4 four-stroke engine in which each cylinder is an **open system**
(mass enters and leaves through the valves). It solves the mass and energy balances at 1-degree crank steps and
reports indicated power, torque, IMEP and efficiency, with a first-law energy balance for any cylinder.

## Run
```bash
pip install -r requirements.txt
python -m streamlit run app.py
```

## Files
| File | Purpose |
|---|---|
| `engine.py` | Physics only: V4 layout solver, valve/orifice flow, `Cylinder` open-system model, ideal Otto benchmark, `simulate()` |
| `app.py` | Streamlit interface (dark UI, animated engine view, plots, energy balance, learn tab, missions) |
| `studio.py` | Design studio, live control, component estimates (analytic, not FEA/CFD; knock index is uncalibrated) |
| `.streamlit/config.toml` | Dark theme |

## Model summary
- Air, ideal gas, constant cv and cp. Mass: dm/dt = mdot_in - mdot_out. Energy: dU/dt = Qcomb - Qloss + sum(mdot*cp*T_up) - mdot_out*cp*T - P dV/dt.
- Slider-crank kinematics, 720 degrees per cycle; firing order and intervals derived from the V angle.
- Wiebe burn after spark; heat release uses an effective 0.7 x LHV; fixed wall heat-transfer coefficient.

Indicated (not brake) values; a teaching model for trends, not a design tool.
