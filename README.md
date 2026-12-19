<!-- README.md -->
<!-- SPDX-FileCopyrightText: Copyright (C) 2026 Sebastien Lenard <sebastien.lenard@gmail.com> and Contributors -->
<!-- SPDX-License-Identifier: MIT -->

Slipos is a code generating landslides and their runout across a digital landscape. This repository also contain scripts to calibrate Slipos using a high-resolution 3-D topographic change dataset obtained before and after and earthquake (here, the Kaikōura earthquake in New Zealand, 2016) and generate figures.

Please cite as Lenard, S.J.P., Bruneau, B., Lague, D., Davy, P., Bernard, T., Jeandet, L. Campforts, B., Argentin, A.-L. and Steer, P.: Reduced-complexity modeling of earthquake-triggered landslides and their runout: Application to the Kaikōura earthquake using pre- and post-event 3-D LiDAR data. Submitted to Earth Surfaces Processes on Dec 19, 2026.

Slipos requires Matlab R2021b and TopoToolbox v2.4 https://github.com/wschwanghart/topotoolbox/releases/tag/2.4 (Schwanghart and Scherler, 2014).

Notable scripts:

- The script runCalibrator.m is used to generate the calibration data.
- These data can be visualized using runCalibratorViewer.m.
- The script runIndividualLandslideStudy.m is used to generate and visualize data for the fault damage zone study. 
- runLandslideViewer.m is used to create the maps of topographic changes.
- runSlipos.m is the script that run the slipos code on a landscape.
