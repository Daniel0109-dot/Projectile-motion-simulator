# Projectile Motion Simulator

A computational physics project developed in Python to simulate, analyze, and compare projectile motion under different physical models.

The project explores analytical mechanics, numerical integration methods, energy analysis, and scientific visualization.

## Overview

The simulator investigates projectile motion under different physical assumptions, progressively increasing the complexity of the mathematical models.

The current implementation includes:

- Ideal projectile motion, neglecting air resistance.
- Projectile motion with linear air resistance.

The project aims to investigate how different physical models affect the projectile's trajectory, velocity, flight time, horizontal range, and mechanical energy.

## Physical Models

### 1. Ideal Projectile Motion

The ideal model assumes constant gravitational acceleration and neglects air resistance.

The governing equations are:

**Horizontal position:**

\[
x(t) = x_0 + v_{0x}t
\]

**Vertical position:**

\[
y(t) = y_0 + v_{0y}t - \frac{1}{2}gt^2
\]

This model provides an analytical reference for validating the numerical methods used in more complex simulations.

### 2. Linear Air Resistance

The linear drag model considers a resistive force proportional to the projectile's velocity:

\[
\vec{F}_d = -b\vec{v}
\]

Where:

- \(b\) is the linear drag coefficient.
- \(\vec{v}\) is the velocity vector.

The equations of motion are:

\[
\frac{dv_x}{dt} = -\frac{b}{m}v_x
\]

\[
\frac{dv_y}{dt} = -g-\frac{b}{m}v_y
\]

The model includes both analytical solutions and numerical approximations using the Explicit Euler method.

This allows direct comparison between analytical and numerical results, as well as investigation of numerical errors.

## Energy Analysis

The simulator evaluates the projectile's mechanical energy throughout its motion.

The implemented quantities include:

- Kinetic energy.
- Gravitational potential energy.
- Mechanical energy.
- Dissipated energy in the presence of air resistance.

The ideal model is used to investigate mechanical energy conservation, while the linear drag model demonstrates mechanical energy dissipation due to resistive forces.

## Technologies

- Python
- NumPy
- Matplotlib
- SciPy

## Current Features

- Configurable initial velocity and launch angle.
- Configurable initial position and gravitational acceleration.
- Configurable projectile mass.
- Analytical solution for ideal projectile motion.
- Analytical solution for linear air resistance.
- Numerical integration using Explicit Euler.
- Analytical and numerical result comparison.
- Impact time calculation.
- Velocity and trajectory analysis.
- Mechanical energy analysis.
- Scientific visualization.

## Roadmap

- [ ] Implement quadratic air resistance.
- [ ] Compare different physical models under equivalent initial conditions.
- [ ] Expand energy analysis to all implemented models.
- [ ] Investigate additional numerical integration methods, including Runge-Kutta.
- [ ] Improve scientific visualization and result presentation.
- [ ] Explore parameter sensitivity and physical model limitations.
- [ ] Extend the simulation to three dimensions.
- [ ] Explore more advanced numerical methods and scientific computing tools.

## Project Status

Currently under development.

This project is part of a broader exploration of computational physics, mathematical modeling, numerical methods, and engineering simulation.

---

*Developed as a learning and engineering portfolio project.*