% This script launch the viewing of the results for calibrations, after determining
% the best fit values with the script runCalibrator.m.
%
% NB: Some other figures need to be implemented for the paper (work in progress 2023-09-15).    @todo

% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11

clear all; close all;

% Input parameters.
%---------------------------------------------------------------------------------------
homeDir = 'C:\Tor\Dev\sebastien-lenard\'; % Home directory.
% depositOnly: 1 or 0. If 1, base sources on observed negative dz in
% observedDzFilename and
% only run the deposition part of Slipos. In that case, cohesionRange and
% phiRange are not used.
depositOnly = 0; % 1 for Fig. 5.

topoToolboxDir = [homeDir 'topotoolbox-master']; % Topotoolbox directory.
% DEM filename of pre-earthquake landscape.
% NB: Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
demFilename = [homeDir 'slipos\Seb\0_Data\Dem_2014_5m.tif'];
% dz filename of landslide erosion and deposition observed data.
% You can set it to '' is depositOnly differs from 1.
% NB: VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
observedDzFilename = [homeDir 'slipos\Seb\0_Data\VM3C2_5m.mat'];

% Fault map.
faultMapFilename = [homeDir 'slipos\Seb\0_Data\HOPEfault.mat'];

% Parameters derived from the best fit (obtained by runCalibrator):
% Culmann unstability and erosion parameters:
cohesion  = 5000; %1047.129; 2024-01-15 %1000;%4000;  % Hillslope cohesion (Pa).
phi       = 25; %18.5;  2024-01-15 %20.5; %41.5;     % Internal friction angle (degrees).

% Deposition parameters:
K         = 0.1585; % Minimal deposit thickness (m).
Sc        = 16.; % Angle of repose in degrees.

% Run Slipos and calibrator F1.
%---------------------------------------------------------------------------------------
addpath(genpath(topoToolboxDir));
grid = RasterGrid(demFilename);
rock = Rock(grid, cohesion, phi, K, Sc);
landslide = Landslide(grid, rock);
observedDzGridObj = load(observedDzFilename).VM3C2;
observedDz = reshape(observedDzGridObj.Z, 1, numel(grid.z));
calibrator = Calibrator(grid, observedDz, cohesion, phi, ...
                K, Sc, depositOnly);
landslide.setCalibrator(calibrator);
landslide.run();
calibrator.calcF1Score();

% Run LandslideViewer
%---------------------------------------------------------------------------------------
landslideViewer = LandslideViewer(landslide);
% Predicted sources and deposits.
caxis = [-25 25];
cmap = 'dz';

% Difference between predicted and observed positive dz.
% (Deposits) Map (Fig. 5b (unused), 8b).
dz = max(landslide.deposits.dzForAllCells - ...
                landslide.sources.dzForAllCells, 0) - ...
                max(observedDz, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Predicted minus observed positive dz variation (m)';
landslideViewer.map(dz, caxis, cmap, thisTitle);   

% Update Fig. 5 2024-04-25.
% Predicted deposits map Fig. 5a.
dz = max(landslide.deposits.dzForAllCells - ...
                landslide.sources.dzForAllCells, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Predicted dz (m)';
landslideViewer.map(dz, caxis, cmap, thisTitle);

% Observed deposits map Fig. 5b.
dz = max(observedDz, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Observed dz (m)';
landslideViewer.map(dz, caxis, cmap, thisTitle);  

% Histogram. Fig. 6c., 9b.
thisXLabel = 'dz (m)';
thisYLabel = 'Count';
landslideViewer.histogram(dz, thisTitle, thisXLabel, thisYLabel);

% Confusion matrix for deposits only.
% True positive: 1, true negative: 2, false positive: 3, false negative: 4, 
% undetermined: 5 (Fig. 5a, 8a).
%---------------------------------------------------------------------------------------
val = calibrator.confusionMatrix.deposits;
caxis = [1 5];
cmap = 'confusionMatrix';
thisTitle = 'Predicted vs observed landslide deposit';
landslideViewer.map(val, caxis, cmap, thisTitle);  


% Distribution of predicted deposit thickness as a function of slope
% (exclude deposits in observed eroded zones) (Fig. 6b, 9a).
%---------------------------------------------------------------------------------------
slope = grid.getSlope();
groups = [-1 0 1 5 10];
thisTitle = 'Predicted positive dz by initial slope';
thisXLabel = 'Slope before landslide (°)';
thisYLabel = 'Number of cells with deposit';
dz = max(landslide.deposits.dzForAllCells - landslide.sources.dzForAllCells, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
landslideViewer.cumulativeHistogram(slope, dz, groups, ...
    thisTitle, thisXLabel, thisYLabel);
legend('no deposit', '0-1m', '1-5m', '5-10m', '>10m'); % no deposit= ~hypsometry

% Distribution of observed deposit thickness as a function of slope
% (exclude deposits in observed eroded zones) (Fig. 6a).
%---------------------------------------------------------------------------------------
slope = grid.getSlope();
groups = [-1 0 1 5 10];
thisTitle = 'Observed positive dz by initial slope';
thisXLabel = 'Slope before landslide (°)';
thisYLabel = 'Number of cells with deposit';
dz = max(observedDz, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
landslideViewer.cumulativeHistogram(slope, dz, groups, ...
    thisTitle, thisXLabel, thisYLabel);
legend('no deposit', '0-1m', '1-5m', '5-10m', '>10m'); % no deposit= ~hypsometry

% Confusion matrix for sources only.
% True positive: 1, true negative: 2, false positive: 3, false negative: 4, 
% undetermined: 5 (Fig. 8c).
%---------------------------------------------------------------------------------------
val = calibrator.confusionMatrix.sources;
faultGridObj = load(faultMapFilename).HOPE;
faultData = faultGridObj.Z; 
val(~isnan(faultData)) = 6;
caxis = [1 6];
cmap = 'confusionMatrixWFault';
thisTitle = 'Predicted vs observed landslide source';
landslideViewer.map(val, caxis, cmap, thisTitle);  

%---------------------------------------------------------------------------------------
%--------------------------------------------------------------------------------------

% Predicted sources and deposits.
caxis = [-25 25];
cmap = 'dz';

dz = landslide.deposits.dzForAllCells - ...
                    landslide.sources.dzForAllCells;
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined

thisTitle = 'Predicted sources and deposits (m)';
landslideViewer.map(dz, caxis, cmap, thisTitle);

% Predicted sources only.
dz = -landslide.sources.dzForAllCells
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
title = 'Predicted sources only';
landslideViewer.map(-landslide.sources.dzForAllCells, caxis, cmap, title);                   
                    
% Predicted deposits only.
dz = landslide.deposits.dzForAllCells;
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
title = 'Predicted deposits only';               
landslideViewer.map(landslide.deposits.dzForAllCells, caxis, cmap, title);   

% Observed sources and deposits.
% Note the bias due to no deposit covering source.
caxis = [-25 25];
dz = observedDz;
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Observed sources and deposits';
landslideViewer.map(observedDz, caxis, cmap, thisTitle); 

% Difference between predicted and observed dz.
dz = landslide.deposits.dzForAllCells - ...
                landslide.sources.dzForAllCells - observedDz;
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Difference predicted vs observed dz';
landslideViewer.map(dz, caxis, cmap, thisTitle);

thisXLabel = 'dz (m)';
thisYLabel = 'Count';
landslideViewer.histogram(dz, thisTitle, thisXLabel, thisYLabel);


% Confusion matrix for sources and deposits.
% True positive: 1, true negative: 2, false positive: 3, false negative: 4.
%--------------------------------------------------------------------------------------
val = calibrator.confusionMatrix.all;
caxis = [1 4];
cmap = 'confusionMatrixWoUndetermined';
thisTitle = 'Confusion matrix for sources and deposits';
landslideViewer.map(val, caxis, cmap, thisTitle);   




% Undetermined cells. Caption Fig. 7. 2024-04-25.
%--------------------------------------------------------------------------------------

tmpPredictedDepositDz = landslide.deposits.dzForAllCells( ...
  ~isnan(landslide.deposits.dzForAllCells) & ~isnan(observedDz));
tmpObservedDz = observedDz(~isnan(landslide.deposits.dzForAllCells) ...
  & ~isnan(observedDz));
undeterminedCellPercentage = sum(tmpPredictedDepositDz > 0 & tmpObservedDz <0) / ...
  sum(tmpPredictedDepositDz > 0) * 100;




% Landslide source volumes vs areas
% Displays source volumes as a function
% of source area. Also displays a log-binned average of the function
% and regression fit,
% Bernard et al. 2021 inventory and regression fit,
% and Massey et al. 2020 scaling.
%--------------------------------------------------------------------------------------
%areaMin = 50; % min area in m^2 taken into account, given resolution of the input DEM 
                %for Slipos.
load([homeDir 'slipos\Seb\0_Data\AdataBernard.mat']);
load([homeDir 'slipos\Seb\0_Data\VdataBernard.mat']);

[bernardAreas indices] = sort(AdataBernard);
bernardVolumes = - VdataBernard(indices);
%indices = find(bernardAreas >= areaMin);
%bernardData.areas = bernardAreas(indices);
%bernardData.volumes = bernardVolumes(indices);
bernardData.areas = bernardAreas;
bernardData.volumes = bernardVolumes;

landslideViewer.volumeVsArea(bernardData);

% Landslide source pdf.
% Displays binned pdf source volumes.
%--------------------------------------------------------------------------------------
landslideViewer.pdfVsVolume(bernardData);
