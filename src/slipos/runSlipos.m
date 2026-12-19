% This script runs the algorithm Slipos once given some parameters cohesion, phi,
% K and Sc. Slipos can be run either from scratch using the pre-earthquake DEM, by 
% parametering depositOnly = 0, or from the observed scars (dz given in the
% observedDzFilename), by parametering depositOnly = 1.

clear all; close all;

% Input parameters.
%-----------------------------------------------------------------------------
homeDir = 'C:\Tor\Dev\sebastien-lenard\'; % Home directory.
topoToolboxDir = [homeDir 'topotoolbox-master']; % Topotoolbox directory.
% DEM filename of pre-earthquake landscape.
% NB: Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
demFilename = [homeDir 'slipos\Seb\0_Data\Dem_2014_5m.tif'];
% dz filename of landslide erosion and deposition observed data.
% You can set it to '' is depositOnly differs from 1.
% NB: VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
observedDzFilename = [homeDir 'slipos\Seb\0_Data\VM3C2_5m.mat'];

% Culmann unstability and erosion parameters:
cohesion  = 20000.;  % Hillslope cohesion (Pa).
phi       = 25.;     % Internal friction angle (degrees).

% Deposition parameters:
K         = 0.2;%2.41;   % Minimal deposit thickness (m).
Sc        = 17.;     % Angle of repose in degrees.

% depositOnly: 1 or 0. If 1, base sources on observed negative dz in
% observedDzFilename and
% only run the deposition part of Slipos. In that case, cohesionRange and
% phiRange are not used.
depositOnly = 0;

% Run Slipos.
%-----------------------------------------------------------------------------
addpath(genpath(topoToolboxDir)); 
grid = RasterGrid(demFilename);
rock = Rock(grid, cohesion, phi, K, Sc);
landslide = Landslide(grid, rock);

if depositOnly == 1
    observedDzData = load(observedDzFilename);
    observedDz = reshape(observedDzData.VM3C2.Z, 1, numel(grid.z)); 
    calibrator = Calibrator(grid, observedDz, cohesion, phi, ...
                K, Sc, depositOnly);
    landslide.setCalibrator(calibrator);
end                
landslide.run();
