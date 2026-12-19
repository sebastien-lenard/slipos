<!-- README.md -->
<!-- SPDX-FileCopyrightText: Copyright (C) 2026 Sebastien Lenard <sebastien.lenard@gmail.com> and Contributors -->
<!-- SPDX-License-Identifier: MIT -->

# Slipos

Slipos is a MATLAB code that simulates landslides and their runout across a digital landscape. This repository also contains tools to calibrate Slipos using high-resolution 3-D topographic change data obtained before and after an earthquake (specifically, the 2016 Kaikōura earthquake in New Zealand) and generate figures for scientific analysis.

Please cite as:  
> Lenard, S.J.P., Bruneau, B., Lague, D., Davy, P., Bernard, T., Jeandet, L., Campforts, B., Argentin, A.-L., and Steer, P. (2026). Reduced-complexity modeling of earthquake-triggered landslides and their runout: Application to the Kaikōura earthquake using pre- and post-event 3-D LiDAR data. *Submitted to Earth Surface Processes and Landforms*.

## Requirements

- **MATLAB** R2021b or newer.
- **TopoToolbox v2.4** (Schwanghart and Scherler, 2014): Available at [https://github.com/wschwanghart/topotoolbox/releases/tag/2.4](https://github.com/wschwanghart/topotoolbox/releases/tag/2.4).

---

## 1. Basic Execution (Running Slipos)

If you simply want to run the Slipos algorithm once on a digital elevation model (DEM) with specific rock parameters, use the dedicated script:

- **`runSlipos.m`**: Sets up the grid, initializes rock parameters (cohesion, internal friction angle $\phi$, minimal deposit thickness $K$, and angle of repose $S_c$), runs the simulation, and models landslide triggering, erosion, and runout.

**How to run:**
1. Open MATLAB and add TopoToolbox to your search path.
2. Open `runSlipos.m`, update the `homeDir` and file paths to match your local directories.
3. Run the script.

---

## 2. Study Reproduction & Calibration 

The scripts in this section are specific to reproducing the analyses, calibrations, and figures presented in the study. 

*Note: Many of the `run*.m` scripts listed below are designed as interactive workflows containing sequences of commands meant to be **copied and pasted directly into the MATLAB command window** or run section-by-section.*

### Key Scripts:
- **`runCalibrator.m`**: Runs parameter sweeps (cohesion, $\phi$, $K$, $S_c$) against observed elevation changes ($\Delta z$) and saves performance metrics (RMSE, Mean Error, F1-scores) to CSV files.
- **`runCalibratorViewer.m`**: Loads calibration CSV outputs and visualizes model performance across parameter spaces using `CalibratorViewer`.
- **`runLandslideViewer.m`**: Generates spatial maps (predicted vs. observed $\Delta z$, confusion matrices, deposit/source thicknesses) and statistical plots (area-volume scaling, probability density functions).
- **`runFaultStudy.m`**: Analyzes the relationship between landslide occurrence/cohesion drop and distance to active faults.
- **`runIndividualLandslideStudy.m`**: Performs individual landslide scar tracking and compares predicted geometry against observed inventories.