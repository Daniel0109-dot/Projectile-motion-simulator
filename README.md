# Projectile Motion Simulator

[Leia este README em português](README.pt-BR.md)

This is my first programming project focused on Physics and Computational Engineering. I built this Python projectile-motion simulator to explore how different models of air resistance affect the motion of an object.

The project started with the familiar ideal projectile-motion problem. As I worked on it, I began exploring analytical solutions, differential equations, numerical integration, and mechanical energy. The current version can run three models separately and compare their results under the same initial conditions.

My goal was not just to produce a trajectory plot. I wanted to understand what each model describes, how its equations translate into code, and what limitations appear when numerical methods are used.

## What the simulator does

The project currently includes three models:

- **Ideal motion:** assumes constant external acceleration and ignores air resistance.
- **Linear drag:** models a resistive force proportional to velocity. The code calculates the analytical solution and also uses Explicit Euler for comparison.
- **Quadratic drag:** models a resistive force proportional to the square of speed. The motion is integrated numerically using Explicit Euler.

For each model, the simulator calculates quantities such as position, velocity, flight time, range, maximum height, impact velocity, and energy. It also generates plots to make the motion easier to inspect.

## Physical models

The motion is two-dimensional, along the horizontal (`x`) and vertical (`y`) axes. I treat the projectile as a particle with constant mass, and the external acceleration remains constant during each simulation.

The initial position is `(x0, y0)`, and the initial velocity has components `Vx` and `Vy`. The vertical axis points upward, and the ground is at `y = 0`. For gravity near Earth's surface, I normally use `ax = 0` and `ay = -9.81 m/s²`.

### 1. Ideal model — no air resistance

This is the simplest model and serves as a reference for the other two. With no drag force, acceleration is constant:

```text
a = (ax, ay)
```

Position and velocity are calculated directly from the analytical equations:

```text
x(t)  = x0 + Vx*t + 0.5*ax*t²
y(t)  = y0 + Vy*t + 0.5*ay*t²

vx(t) = Vx + ax*t
vy(t) = Vy + ay*t
```

Since there is no need to approximate the motion step by step, this model also gives me a reference for evaluating the drag models.

### 2. Linear drag model

In this model, the resistive force points opposite to the motion and its magnitude is proportional to speed:

```text
Fd = -b*v
```

`b` is the linear drag coefficient, measured in kg/s. Applying Newton's second law gives:

```text
a = a_ext - (b/m)*v
```

For constant external acceleration, an analytical solution for velocity is available. Its components are:

```text
vx(t) = (Vx - m*ax/b)*exp(-b*t/m) + m*ax/b
vy(t) = (Vy - m*ay/b)*exp(-b*t/m) + m*ay/b
```

Position is also calculated analytically by integrating the velocity expressions:

```text
x(t) = x0 + (m/b)*(Vx - m*ax/b)*(1 - exp(-b*t/m)) + (m*ax/b)*t
y(t) = y0 + (m/b)*(Vy - m*ay/b)*(1 - exp(-b*t/m)) + (m*ay/b)*t
```

Alongside the analytical solution, I implemented Explicit Euler to calculate the motion numerically. This lets me compare both approaches and observe the error introduced by numerical integration.

The code determines impact time from the analytical vertical position. Depending on the initial conditions, it can identify immediate impact, find a later impact, or report that the projectile does not return to the ground. When needed, root finding uses `scipy.optimize.brentq`.

### 3. Quadratic drag model

Here, resistance depends on the square of speed. The drag force is:

```text
Fd = -0.5*rho*Cd*A*|v|*v
```

The parameters are:

- `rho`: fluid density, in kg/m³;
- `Cd`: dimensionless drag coefficient;
- `A`: projectile frontal area, in m²;
- `m`: projectile mass, in kg.

To simplify the equation, I define:

```text
k = rho*Cd*A/(2*m)
```

The acceleration then becomes:

```text
a = a_ext - k*|v|*v
```

In components, the speed magnitude is `sqrt(vx² + vy²)`, so:

```text
ax = ax_ext - k*sqrt(vx² + vy²)*vx
ay = ay_ext - k*sqrt(vx² + vy²)*vy
```

Unlike the linear-drag model, I have not implemented a general analytical solution for this model. I therefore calculate the motion numerically using Explicit Euler.

I also implemented impact detection with interpolation at the ground crossing. A possible tangential contact is handled approximately, using the local acceleration as an estimate. The model also has a maximum step limit and checks for non-finite numerical values.

When the conditions allow it, the code calculates the terminal-velocity vector associated with the balance between external acceleration and quadratic drag.

## Energy analysis

Besides tracking the trajectory, I wanted to see how mechanical energy behaves in each model. The simulator calculates kinetic, potential, and mechanical energy.

Kinetic energy is:

```text
Ec = 0.5*m*(vx² + vy²)
```

Since the program allows constant external acceleration in any direction, the potential energy used is:

```text
Ep = -m*(ax*x + ay*y)
```

For the usual gravity case, with `ax = 0` and `ay = -g`, this reduces to `Ep = m*g*y`.

Mechanical energy is the sum of the two:

```text
Em = Ec + Ep
```

In the ideal model, mechanical energy should remain constant. In the validation I performed, the maximum variation was approximately `1.14e-12 J`, which is consistent with floating-point rounding.

### Dissipated energy in the linear-drag model

The power removed from the motion by drag is:

```text
Pd = b*(vx² + vy²)
```

Since the main solution for this model is analytical, I calculate dissipated energy from the mechanical-energy balance:

```text
Ed(t) = Em(0) - Em(t)
```

I also integrate power numerically over time:

```text
Ed_integral(t) = integral of Pd(t) from 0 to t
```

Comparing the two results makes it possible to inspect the numerical integration error in the power integral. In the run shown in this README, their final difference was approximately `2.18e-9 J`.

### Dissipated energy in the quadratic-drag model

For quadratic drag, dissipated power is:

```text
Pd = k*m*|v|³
```

Dissipated energy is estimated by numerically integrating this power:

```text
Ed(t) = integral of k*m*|v(t)|³ from 0 to t
```

I also calculate the decrease in mechanical energy:

```text
Delta_Em(t) = Em(0) - Em(t)
```

These two values are not exactly equal in the simulation. Since the trajectory is calculated with Explicit Euler, the mechanical-energy change is also affected by the method's integration error. The power integral is my numerical estimate of physical dissipation; the difference between the two measures helps track the energy error.

## Numerical method

The numerical method used in the drag models is **Explicit Euler**. I chose to start with it because it is straightforward to implement and makes the connection between the differential equations and the simulation steps easy to follow.

At each step, I calculate acceleration from the current state, then update velocity and position:

```text
v_(n+1) = v_n + a_n*dt
r_(n+1) = r_n + v_n*dt
```

`dt` is the time step. Euler's method is first order: under regular conditions, reducing the step tends to improve the approximation, but it also increases the number of calculations.

For linear drag, I can compare Euler with the analytical solution. For quadratic drag, since I do not have an analytical solution implemented as a reference, I examined the numerical behavior by reducing the time step and checking whether the results converge.

The time step is a numerical choice, not a physical property of the projectile. A smaller step does not automatically make every simulation correct, but it gives better control over the approximation within the method's limitations.

## Project structure

```text
Projectile-motion-simulator/
│
├── Models/
│   ├── ideal.py
│   ├── linear_drag.py
│   ├── quadratic_drag.py
│   └── validation.py
│
├── Comparisons/
│   └── Comparison.py
│
├── Results/
│   ├── Comparisons/
│   └── Individual/
│
├── main.py
├── README.md
├── README.pt-BR.md
└── .gitignore
```

- `Models/ideal.py`: contains the ideal model and its analytical solution.
- `Models/linear_drag.py`: contains the linear-drag model, its analytical solution, and the Euler comparison.
- `Models/quadratic_drag.py`: contains the quadratic-drag model integrated numerically.
- `Models/validation.py`: groups parameter-validation functions used by the models.
- `Comparisons/Comparison.py`: runs all three models with predefined parameters, prints tables, and creates comparison plots.
- `main.py`: lets the user choose and run a model from the terminal.
- `Results/`: stores plots from individual simulations and model comparisons.

## Installation

The project uses Python and the NumPy, Matplotlib, SciPy, and Pandas libraries.

From the project directory, create and activate a virtual environment.

**Windows (PowerShell):**

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install numpy matplotlib scipy pandas
```

**Linux / macOS:**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install numpy matplotlib scipy pandas
```

I have not included a dependency file with pinned versions yet. The commands above install the required libraries, but do not guarantee the exact same versions used during development.

## Running the simulator

### Run an individual model

From the project root, run:

```bash
python main.py
```

The program displays a menu with the three models. After choosing one, enter the initial conditions and the requested parameters. Linear drag requires `b`; quadratic drag requires `Cd`, `A`, and `rho`.

The command-line interface uses `dt = 0.00005 s` as the default time step for numerical drag calculations. The ideal model is analytical and does not depend on this step to calculate the motion.

### Compare all three models

To run the comparison, use:

```bash
python Comparisons/Comparison.py
```

The script uses a set of parameters defined in the file, runs all three models, prints comparison tables, and opens five plots:

1. Projectile trajectories;
2. Horizontal velocity over time;
3. Vertical velocity over time;
4. Mechanical energy over time;
5. Dissipated energy over time for the drag models.

The comparison parameters can be changed near the beginning of `Comparisons/Comparison.py`.

**A note about the dissipated-energy plot:** in the current code, the linear-drag curve uses the energy calculated from the mechanical-energy balance (`energia_dissipada`), while the quadratic-drag curve uses the cumulative power integral under that same key. The table uses `energia_dissipada_total`, which is the final value of the power integral for both drag models. Therefore, the two plotted curves do not use exactly the same estimator, even though the table compares power-integral dissipation for both models.

## One comparison I ran

To compare the linear and quadratic models under similar initial conditions, I chose parameters that make the initial magnitudes of their drag forces almost equal.

The values were:

| Parameter | Value |
|---|---:|
| Initial horizontal velocity (`Vx`) | 30 m/s |
| Initial vertical velocity (`Vy`) | 40 m/s |
| Horizontal acceleration (`ax`) | 0 m/s² |
| Vertical acceleration (`ay`) | -9.81 m/s² |
| Initial position (`x0`, `y0`) | (0, 0) m |
| Mass (`m`) | 1 kg |
| Linear drag (`b`) | 0.144 kg/s |
| Quadratic drag (`Cd`) | 0.47 |
| Frontal area (`A`) | 0.01 m² |
| Fluid density (`rho`) | 1.225 kg/m³ |
| Time step (`dt`) | 0.00001 s |

The initial speed is `sqrt(30² + 40²) = 50 m/s`. The initial drag forces are therefore:

```text
Linear drag:     Fd = 0.144*50 = 7.2 N
Quadratic drag:  Fd = 0.5*1.225*0.47*0.01*50² = 7.196875 N
```

Their magnitudes differ by approximately 0.043%. I chose this setup so the comparison would start with almost equal drag forces. This does not mean the models are equivalent throughout the motion: in the linear model, force depends on `|v|`; in the quadratic model, it depends on `|v|²`.

### Results

These are the results from the run with the parameters above. Values are rounded to three decimal places.

| Quantity | Ideal | Linear drag | Quadratic drag |
|---|---:|---:|---:|
| Flight time (s) | 8.155 | 6.999 | 7.135 |
| Range (m) | 244.648 | 132.289 | 157.450 |
| Maximum height (m) | 81.549 | 59.237 | 62.672 |
| Horizontal impact velocity (m/s) | 30.000 | 10.950 | 16.403 |
| Vertical impact velocity (m/s) | -40.000 | -28.658 | -31.472 |
| Impact speed (m/s) | 50.000 | 30.679 | 35.490 |
| Total dissipated energy (J) | 0 | 779.402 | 620.219 |

In this simulation, both drag models produced a shorter range, lower maximum height, and lower impact speed than the ideal model. I also found it interesting that the linear and quadratic models produced different trajectories even though their initial drag forces were almost equal. This happens because their drag forces change differently as speed changes.

### What I observed in the energy analysis

For the ideal model, the maximum variation in mechanical energy was approximately `1.14e-12 J`, a very small value consistent with the computer's numerical precision.

For linear drag, I compared dissipated energy from the mechanical-energy balance with the numerical power integral:

- Mechanical-energy balance: approximately `779.4022453146 J`;
- Power integral: approximately `779.4022453167 J`;
- Final difference: approximately `2.18e-9 J`.

For quadratic drag, I obtained:

- Mechanical-energy decrease calculated from the Euler trajectory: approximately `620.216254 J`;
- Integrated drag power: approximately `620.218989 J`.

The difference is small, but it should not be ignored. The quadratic model's trajectory is approximated by Euler, so the mechanical-energy change also carries integration error. The power integral is a separate numerical estimate and has its own quadrature error.

## How I checked the results

During development, I checked each model separately and then ran the integrated comparison.

- **Ideal model:** I checked mechanical-energy conservation and compared the numerical results with the analytical expressions.
- **Linear drag:** I compared position and velocity calculated by Euler with the analytical solution. I also compared dissipated energy from the mechanical-energy balance with the power integral.
- **Quadratic drag:** I tested immediate impact, launches from ground level, launches from a positive initial height, a case with no impact, and a zero-drag case.
- **Quadratic-drag convergence:** I reduced the time step across different runs. Impact time, maximum height, range, and energy discrepancy showed the convergence trend expected from Explicit Euler.
- **Integration:** I ran all three models through the comparison script and exercised all three choices in `main.py`.

These checks show that the implementation behaves consistently in the cases I tested. They do not mean that the model is exact for every parameter or that it has been validated against experiments.

## Limitations I am aware of

The simulator has an intentionally limited scope. It does not currently model:

- three-dimensional motion;
- changes in projectile mass;
- time-varying external acceleration;
- wind, lift, buoyancy, or the Magnus effect;
- changes in frontal area or projectile orientation;
- variations in fluid density;
- collisions with obstacles or surfaces other than the horizontal ground.

Explicit Euler is also a first-order method, and its accuracy depends on the time step. Impact location by interpolation is an approximation as well; the tangential-contact treatment is more approximate still. Finally, the numerical integration of dissipated power has its own quadrature error.

The purpose of this project is to study physical models and numerical methods, not to replace a high-fidelity aerodynamic solver or experimental measurements.

## Ideas for future work

Some ideas that could become extensions or separate projects later:

- compare Euler with higher-order methods such as Runge–Kutta;
- study other force models, such as wind and lift;
- extend the motion to three dimensions;
- carry out more systematic parameter-sensitivity and numerical-error studies;
- improve result export and visualization;
- compare simulations with experimental data.

I have not implemented these ideas in this version. I chose to focus on the three current models, understand their differences, check the results, and finish a first working version.

## Why I made this project

I chose this project because it brings together subjects I want to study further: Physics, Mathematics, programming, and numerical methods. While developing it, I had to turn equations into algorithms, handle impact conditions, compare an analytical solution with a numerical approximation, and investigate how energy behaves.

Since this is my first project in this area, it has also taught me things beyond writing code: organizing files, separating responsibilities, testing assumptions, recognizing limitations, and documenting what I have built. There are still many things I could explore, but I think it is important to finish a project with a defined scope and results I can explain.