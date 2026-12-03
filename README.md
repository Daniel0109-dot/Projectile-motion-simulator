# Projectile Motion Simulator

A Python-based computational physics project focused on simulating and analyzing projectile motion through numerical computation and scientific visualization.

## Overview

This project implements an ideal projectile motion model, considering constant gravitational acceleration and neglecting air resistance.

The simulation calculates the projectile's horizontal and vertical positions over time using NumPy and presents the results through scientific visualizations with Matplotlib.

## Physical Model

The current implementation uses the equations:

- Horizontal position:
  \(x(t) = x_0 + v_0\cos(\theta)t\)

- Vertical position:
  \(y(t) = y_0 + v_0\sin(\theta)t - \frac{1}{2}gt^2\)

The simulation also determines the projectile's flight time and horizontal range.

## Technologies

- Python
- NumPy
- Matplotlib

## Current Features

- Configurable initial velocity and launch angle.
- Configurable initial position and gravitational acceleration.
- Vectorized position calculations using NumPy.
- Analytical calculation of impact time.
- Projectile trajectory visualization.
- Vertical velocity analysis.
- Basic simulation results and physical parameters.

## Roadmap

- [ ] Improve scientific visualization and result presentation.
- [ ] Validate analytical results against numerical approximations.
- [ ] Investigate numerical errors and time-step sensitivity.
- [ ] Implement air resistance models.
- [ ] Explore numerical integration methods, including Euler and Runge-Kutta.
- [ ] Extend the simulation to three dimensions.
- [ ] Explore SciPy for solving differential equations.

## Project Status

Currently under development.

This project is part of a broader exploration of scientific computing, numerical methods, and computational physics.

---

*Developed as a learning and engineering portfolio project.*