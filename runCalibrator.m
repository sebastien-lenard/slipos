% This script is used to calibrate the model based on observations 
% (here the Kuruhoa lidar dataset) and giving a range of cohesion, phi, K and Sc.
% We can also parameter depositOnly if we use the scars observed rather than model
% them.
% The results are stored in a csv file (outputfilename).

clear all; close all;

% Input parameters.
%-----------------------------------------------------------------------------
homeDir = 'C:\Tor\Dev\sebastien-lenard\'; % Home directory.
topoToolboxDir = [homeDir 'topotoolbox-master']; % Topotoolbox directory.
% DEM filename of pre-earthquake landscape.
% NB: Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
demFilename = [homeDir 'slipos\Seb\0_Data\Dem_2014_5m.tif'];
% dz filename of landslide erosion and deposition observed data.
% Keep empty if you want to run the complete Slipos
% Fill in if you only want to run deposition from observed erosion data.
% NB: VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
observedDzFilename = [homeDir 'slipos\Seb\0_Data\VM3C2_5m.mat'];

% Culmann unstability and erosion parameters:
cohesionRange  = [1258.92541179417	1318.25673855641	1380.38426460289	1445.43977074593	1513.56124843621	1584.89319246111	1659.58690743756	1737.80082874938	1819.70085860998	1905.46071796325]; %logspace(3, 5, 101); %5000:50000; %7500; %10000:2500:12500; %[5000 10000]; %5000:5000:40000;  %5000:5000 % Range of hillslope cohesion (Pa). 
phiRange       = 15:0.5:50;
;   %15:1  % Range of internal friction angle (degrees).

% Deposition parameters:
KRange         = 0.1585; %logspace(-2, 1, 101); %0.1585; %logspace(-2, 1, 101); %101); % Range of minimal deposit  -2
                                            % thickness (m).
ScRange        = 16; %1:0.5:40; %16; %5:0.5:30;  %0.5   % Range of angle of repose in degrees.

% depositOnly: 1 or 0. If 1, base sources on observed negative dz and
% only run the deposition part of Slipos. In that case, cohesionRange and
% phiRange are not used.
depositOnly = 0;

% Filename of the file where output calibration results are saved.
outputFilename = ['slipos_calibration_' datestr(now, 'yymmddHHMMSS') '.csv'];

% Run Calibration.
%-----------------------------------------------------------------------------
addpath(genpath(topoToolboxDir)); 
grid = RasterGrid(demFilename);
observedDzData = load(observedDzFilename);
observedDz = reshape(observedDzData.VM3C2.Z, 1, numel(grid.z));

espEnv.configParallelismPool();
parfor i = 1:length(cohesionRange)
    cohesion = cohesionRange(i);
    outputFilename = ['slipos_calibration_' num2str(cohesion) '.csv'];
    calibrator = Calibrator(grid, observedDz, cohesionRange, phiRange, ...
                KRange, ScRange, depositOnly);
    calibrator.run(outputFilename);
end
