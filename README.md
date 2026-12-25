# Petroleum-Engineering-Computational-Models-SampleCode
MATLAB and C# implementations of reservoir simulation, compositional grading, phase behavior, and well performance models.
# Petroleum Engineering Computational Models

This repository contains selected computational projects
developed in petroleum engineering, focusing on reservoir
simulation, fluid phase behavior, and well performance modeling.

The projects were implemented using MATLAB and C# and
demonstrate the numerical modeling of petroleum engineering
problems.

## Projects

### 1. Two-Dimensional Two-Phase Reservoir Simulation
**Language:** MATLAB  
**Course:** Advanced Reservoir Modeling and Simulation  
**File:** Sample_Project1.rar

A two-dimensional, two-phase reservoir simulator was developed
to model simultaneous water injection and oil production.

The reservoir initially contains oil and includes a low-permeability
shale layer.

The simulator uses the finite difference method and the
Implicit Pressure Explicit Saturation (IMPES) approach.

The project includes:

- Formulation of governing flow equations.
- Two-dimensional finite difference discretization.
- Simulation of water injection and oil production.
- Calculation of daily and cumulative oil production.
- Evaluation of bottom-hole pressure and oil recovery.
- Simulation until a water cut of 95% is reached.
- Sensitivity analysis of grid-block size and time step.

### 2. Reservoir Compositional Grading
**Language:** MATLAB  
**Course:** Reservoir Fluid Phase Behavior  
**File:** CG Project.rar

A numerical model was developed to investigate vertical
compositional variations in petroleum reservoirs and
estimate the gas-oil contact (GOC) depth.

The model considers gravitational segregation and
temperature-related effects.

The project includes:

- Compositional grading under isothermal conditions.
- Non-isothermal compositional grading using the passive model.
- Thermal diffusion calculations using the Haase and Kempers models.
- Implementation of cubic equations of state.
- Component fugacity calculations.
- Phase stability analysis and flash calculations.
- Numerical solution using the Newton-Raphson method.
- Gas-oil contact detection.

The project also investigates numerical convergence
challenges and compares selected results with WinProp.

## 3. Well Performance and IPR Modeling
**Language:** C#  
**File:** TIPRCalculations.cs

This code is part of a larger petroleum engineering software
application and implements well performance and Inflow
Performance Relationship (IPR) calculations.

The provided file is not independently executable, as it
depends on additional packages and software components
that have not been disclosed to maintain project confidentiality.

## Repository Contents

| File | Description |
|------|-------------|
| Sample_Project1.rar | MATLAB two-phase reservoir simulation project |
| CG Project.rar | MATLAB compositional grading project |
| TIPRCalculations.cs | C# well performance and IPR calculations |

## Notes

These projects were developed for academic and educational
purposes. The numerical implementations reflect the
assumptions and limitations described in the corresponding
project documentation.
