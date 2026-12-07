# ShiftVector — Moving-Mass TVC & Solar-Sublimation CubeSat Simulation

**ShiftVector** is a physics-based Python simulation of a **10 kg (6U) CubeSat** at **500 km Low Earth Orbit (LEO)** that replaces 8–12 attitude RCS thrusters and heavy mechanical gimbals with:
1. **Moving-Mass Thrust Vector Control (MM-TVC):** Sliding an internal 2 kg battery pack ($\pm 10\text{ cm}$) to shift the spacecraft Center of Mass ($\vec{r}_{\text{COM}} = \pm 2\text{ cm}$), generating steering torque $\vec{\tau} = \vec{r}_{\text{COM}} \times \vec{F}$ from a single fixed $1\text{ N}$ thruster.
2. **Solid-to-Gas Solar Sublimation + Origami Plenum:** Storing solid iodine ($\text{I}_2$) safely at zero pressure during launch, unfolding a Kevlar/Mylar origami plenum chamber in orbit, and using an electrochromic smart window ($1{,}361\text{ W/m}^2$ solar flux) to sublimate propellant into a pressurized accumulator for crisp burst maneuvers.
3. **Orbital Phasing Debris Avoidance:** Re-centering the COM ($\vec{\tau} = 0$) and firing a $10\text{ s}$ phasing burn ($\Delta v = 1.0\text{ m/s}$) to achieve a **~68 km along-track miss distance** over 4 orbits (~6.3 hours).

## Project Structure

```text
shiftvector-cubesat-sim/
├── shiftvector/
│   ├── config.py             # 6U CubeSat, propulsion, and LEO parameters
│   ├── mm_tvc.py             # Bang-bang MM-TVC rigid-body dynamics
│   ├── sublimation.py        # Solar iodine sublimation & origami plenum model
│   ├── orbital_avoidance.py  # 2D Keplerian RK4 orbit propagator
│   └── plotting.py           # Standalone SVG chart generator
├── tests/
│   └── test_physics.py       # Unit tests for physics & conservation laws
├── results/                  # Generated SVG plots and summary.json
├── run_simulation.py         # Main simulation entrypoint
└── requirements.txt
```

## Quick Start

```bash
pip install -r requirements.txt
python3 run_simulation.py
python3 -m unittest discover -s tests -v
```

## Simulation Outputs

Running `python3 run_simulation.py` generates telemetry in `results/summary.json` and SVG plots in `results/`:
- `results/mm_tvc_slew.svg` — Bang-bang $90^\circ$ slew and counter-torque stop ($\omega \to 0$)
- `results/solar_sublimation_plenum.svg` — Solar charging & origami plenum burst pressure cycle
- `results/orbital_debris_avoidance.svg` — 4-orbit debris miss distance growth in 500 km LEO
