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
depositOnly = 0; % 1 for Fig. 4 (formerly 5). 0 for Fig. 6 (formerly 8).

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
runoutScenario = 2; % 1 best fit, 2 dc 5kPA, phi 20
% Culmann unstability and erosion parameters:
switch runoutScenario
    case 1
        cohesion  = 2000; %1047.129; 2024-01-15 %1000;%4000;  % Hillslope cohesion (Pa).
        phi       = 43.5; %20; %18.5;  2024-01-15 %20.5; %41.5;  % Internal friction angle (degrees).
    case 2
        cohesion  = 35000; 
        phi       = 20;
    case 3
        cohesion  = 15000; 
        phi       = 30;
    case 4
        cohesion  = 3000; 
        phi       = 30;
    case 5
        cohesion  = 3000; 
        phi       = 20;
end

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

if depositOnly
    % Fig. 5.
    %-----------------------------------------------------------------------------------
    % Predicted deposits.
    caxis = [-25 25];
    cmap = 'dz';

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

    % Confusion matrix for deposits only.
    % True positive: 1, true negative: 2, false positive: 3, false negative: 4, 
    % undetermined: 5 . Fig. 5c.
    %-----------------------------------------------------------------------------------
    val = calibrator.confusionMatrix.deposits;
    caxis = [1 5];
    cmap = 'confusionMatrix';
    thisTitle = 'Predicted vs observed landslide deposit';
    landslideViewer.map(val, caxis, cmap, thisTitle);
end    

if ~depositOnly
  % Fig. 8.
  %-------------------------------------------------------------------------------------
  % Predicted sources and deposits.
  caxis = [-25 25];
  cmap = 'dz';

  % Predicted sources and deposits. Fig.8a
  dz = landslide.deposits.dzForAllCells - ...
                      landslide.sources.dzForAllCells;
  dz(calibrator.confusionMatrix.sources == 5 | ...
                  calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined

  thisTitle = 'Predicted sources and deposits (m)';
  landslideViewer.map(dz, caxis, cmap, thisTitle);

  % Observed sources and deposits. Fig.8c
  % Note the bias due to no deposit covering source.
  caxis = [-25 25];
  dz = observedDz;
  dz(calibrator.confusionMatrix.sources == 5 | ...
                  calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
  thisTitle = 'Observed sources and deposits (m)';
  landslideViewer.map(observedDz, caxis, cmap, thisTitle); 

  % Confusion matrix for sources only. Fig. 8b
  % True positive: 1, true negative: 2, false positive: 3, false negative: 4, 
  % undetermined: 5 . Fig. 5c.
  %-------------------------------------------------------------------------------------
  val = calibrator.confusionMatrix.sources;
  faultGridObj = load(faultMapFilename).HOPE;
  faultData = faultGridObj.Z; 
  val(~isnan(faultData)) = 6;
  caxis = [1 6]; % [1 5] if no fault displayed.
  cmap = 'confusionMatrixWFault';
  thisTitle = 'Predicted vs observed landslide source';
  landslideViewer.map(val, caxis, cmap, thisTitle); 
   

  % Confusion matrix for deposits only. Fig. 8d (same as Fig. 5c).
  % True positive: 1, true negative: 2, false positive: 3, false negative: 4, 
  % undetermined: 5 .
  %-------------------------------------------------------------------------------------
  val = calibrator.confusionMatrix.deposits;
  val(~isnan(faultData)) = 6;
  caxis = [1 6]; % [1 5] if no fault displayed.
  cmap = 'confusionMatrixWFault';
  thisTitle = 'Predicted vs observed landslide deposit';
  landslideViewer.map(val, caxis, cmap, thisTitle); 
end


% . Segmentation  of predicted landslides.
% And statistics on number of scars/deposits and volumes.
%---------------------------------------------------------------------------------------
% Similar call in runIndividualLandslideStudy.m.
% -> identifie les glissements.
    % avec une fonction connected components : bwlabel().
    % boucle for donnant matrice pour chaque landslide liste des indices
    %    indobs
isPredSource = reshape(landslide.sources.dzForAllCells > 0, ...
  size(landslide.grid.gridObj.Z));
[predLandslideIdMap, predLandslideNb] = bwlabel(isPredSource, 8);
    % obsLandslideIdMap: Matrix with values representing identification of individual
    %   landslides. Connectivity including diagonals (8).
    
isPredDeposit = reshape(landslide.deposits.dzForAllCells > 0, ...
  size(landslide.grid.gridObj.Z));
[predDepositIdMap, predDepositNb] = bwlabel(isPredDeposit, 8);




% Difference between predicted and observed positive dz.
% (Deposits) Map (8b).
caxis = [-25 25];
cmap = 'dz';
dz = max(landslide.deposits.dzForAllCells - ...
                landslide.sources.dzForAllCells, 0) - ...
                max(observedDz, 0);
dz(calibrator.confusionMatrix.sources == 5 | ...
                calibrator.confusionMatrix.deposits == 5) = 0; % Remove undetermined
thisTitle = 'Predicted minus observed positive dz variation (m)';
landslideViewer.map(dz, caxis, cmap, thisTitle);   

% Histogram. Fig. 6c., 9b.
thisXLabel = 'dz (m)';
thisYLabel = 'Count';
landslideViewer.histogram(dz, thisTitle, thisXLabel, thisYLabel);
\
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



%---------------------------------------------------------------------------------------
%--------------------------------------------------------------------------------------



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
% Fig. 10a-d, using full slipos best fit.
%--------------------------------------------------------------------------------------
%areaMin = 50; % min area in m^2 taken into account, given resolution of the input DEM 
                %for Slipos.
load([homeDir 'slipos\Seb\0_Data\AdataBernard.mat']);
load([homeDir 'slipos\Seb\0_Data\VdataBernard.mat']);

% 2025-04-02. The Bernard data of area and volume initially supplied (before 2025-04-02)
% seem incorrect (1400+ landslides while Paper says 433).
% I took Bernard data file named 3D_predicted_source_inventory.csv, on zenodo and combined
% the columns area and volume, Area and Sum_vertM3C2_distance in two new files.
load([homeDir 'slipos\Seb\0_Data\AdataBernardOriginal.mat']);
load([homeDir 'slipos\Seb\0_Data\VdataBernardOriginal.mat']);
VdataBernard = -VdataBernard; % different sign from data in initially supplied file.

[bernardAreas indices] = sort(AdataBernard);
bernardVolumes = - VdataBernard(indices);
%indices = find(bernardAreas >= areaMin);
%bernardData.areas = bernardAreas(indices);
%bernardData.volumes = bernardVolumes(indices);
bernardData.areas = bernardAreas;
bernardData.volumes = bernardVolumes;

% Fig. 10a or 10c. Area–volume relationship.
%--------------------------------------------------------------------------------------
method = 0; % 0: using individual modeled landslides, 1: using amalgamation of
  % individual modeled landslides (connecting source cells independently from individual
  % modeled landslides).
landslideViewer.volumeVsArea(bernardData, method);

% Fig. 10b or 10d. Landslide source pdf.
% Displays binned pdf source areas.
%--------------------------------------------------------------------------------------
landslideViewer.pdfVsArea(bernardData, method);
  % 0: using individual modeled landslides, 1: using amalgamation of
  % individual modeled landslides (connecting source cells independently from individual
  % modeled landslides).

% Supplementary Fig? Landslide source pdf.
% Displays binned pdf source volumes.
%--------------------------------------------------------------------------------------
landslideViewer.pdfVsVolume(bernardData);