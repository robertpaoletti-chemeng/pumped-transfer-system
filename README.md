# Pumped transfer system

MATLAB model of water being pumped from one open tank to another through a 118 m line. As one tank empties and the other fills, the static head rises, so the pump delivers less and less.

**Main result:** flow falls from **78 to 10 L/min over 34.9 hours**, moving **76.8 m³** of water.

![Flowrate against time](results/flowrate_vs_time.png)

🎥 **[Watch the 10-minute walkthrough](video/project_walkthrough.mp4)**, where I explain the design, the code and the results.

---

## The system

| Item | Value |
|---|---|
| Pipe | 40 mm commercial steel, 118 m long |
| Minor losses | K = 5.24 (entrance, two gate valves, check valve, two elbows, exit) |
| Tanks | 5.0 m and 3.5 m diameter |
| Starting level difference | 10 m |
| Pump | Pedrollo CPm 130, fitted as a quadratic through three datasheet points |

The first pump I looked at could not overcome the static head, so I rejected it and chose this one.

## How it works

At each 5 s step the model:

1. Finds the flow where the pump head equals the system head. The friction factor (Haaland) depends on the flow, so this is solved by iteration.
2. Updates both tank levels with a mass balance, using an Euler step.
3. Checks whether to stop: the receiving tank has risen 8 m, no operating point exists, or the flow is below 10 L/min.

$$H_{sys} = \Delta z + \left(f_D\frac{L}{D} + K\right)\frac{v^2}{2g}$$

![Pump curve with the first and last system curves](results/pump_and_system_curves.png)

## Checks

- The volume leaving one tank matches the volume entering the other to within 10⁻¹² m³
- Pump and system heads agree to within 10⁻¹⁴ m
- Flow stays turbulent throughout (Reynolds number 41,300 down to 5,300)

## Limitations

- The pump curve comes from three points, so it is approximate
- Water at constant temperature, and valves always fully open
- The run stops on minimum flow just before the 8 m target: the tank has risen 7.98 m

## Files

| File | What it does |
|---|---|
| `src/pumped_transfer_model.m` | The full model, checks and plots |
| `src/duty_point_animation.m` | Animates the operating point moving along the pump curve |
| `results/` | Plots and the animation |
| `video/project_walkthrough.mp4` | My narrated presentation of the project |

Run `src/pumped_transfer_model.m` in MATLAB. No toolboxes are needed.

---

Second-year Transport Phenomena project, University College Dublin, spring 2026.
