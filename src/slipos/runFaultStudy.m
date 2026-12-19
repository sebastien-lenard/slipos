% Fault study. (Fig. 9b or previous try that failed? 2025-04-30).
% This script is used to calculate the optimal cohesion C to rupture each cell that
% is an observed source of a landslide (here the Kuruhoa lidar dataset). Note that the
% cohesion is probably a minimal value and not the real value, since calculation are
% based on culmann unstable cells, and not on failing plane. 
%
% Calibrate the model based on observations 
% (here the Kuruhoa lidar dataset) and giving a range of cohesion, phi, K and Sc.
% We can also parameter depositOnly if we use the scars observed rather than model
% them.
% The results are stored in a or several csv file(s) (outputfilename). To present the
% results using CalibratorViewer, it is necessary to merge the files in 1 .csv,

% author: Sebastien Lenard
% date: 2023-12-26

%{  
    Deposition only:
    ----------------
    params:
    - Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
    - VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
    - cohesionRange  = NaN;
    - phiRange       = 15:0.5:60;
    - KRange         = logspace(-2, 1, 101);
    - ScRange        = 1:0.5:40;
    - depositOnly = 1;
    
    Full-slipos:
    ------------
    Generation of the case in  full_slipos_calibration_J20231223.csv with params:
    - Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
    - VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
    - cohesionRange  = logspace(3, 5, 101);
    - phiRange       = 15:0.5:60;
    - KRange         = 0.1585;
    - ScRange        = 16;
    - depositionOnly = 0;
    
%}
   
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

% Fault map.
faultMapFilename = [homeDir 'slipos\Seb\0_Data\HOPEfault.mat'];

% Culmann unstability parameters:
cohesionRange  = flip([1:1:9, 10:10:90, 100:100:900, 1000:1000:40000]); 
    % Range of hillslope cohesion (Pa). 
phi       = 30; % Internal friction angle (degrees).
    % Here we take a plausible, unique value for sandstone.

% Deposition parameters (we don't deposit, but these params are necessary to instantiate
% a Rock object.
K        = 0.1585;  % Minimal deposit thickness (m).
Sc        = 16; % Angle of repose in degrees.

cohesionInit = 40000; % Initial (pre-earthquake) cohesion in kPa.

% Run Landslide.calcUnstableCells() for each cohesion.
%---------------------------------------------------------------------------------------
addpath(genpath(topoToolboxDir)); 
grid = RasterGrid(demFilename);
observedDzData = load(observedDzFilename);
observedDz = reshape(observedDzData.VM3C2.Z, 1, numel(grid.z));
minimalCohesionToBeStable = NaN(size(observedDz));
for cohesionIdx = 1:length(cohesionRange)
    cohesion = cohesionRange(cohesionIdx);
    fprintf('Starting cohesion %d %0f...\n', cohesionIdx, cohesion);
    rock = Rock(grid, cohesion, phi, K, Sc);
    landslide = Landslide(grid, rock);
    landslide.calcUnstableCells();
    isUnstableCell = zeros(size(observedDz));
    isUnstableCell(landslide.unstableCells.all) = 1;
    minimalCohesionToBeStable(isUnstableCell & ...
        isnan(minimalCohesionToBeStable)) = cohesion;
    fprintf('Done cohesion %d %0f.\n', cohesionIdx, cohesion);
end

minimalCohesionDeltaToBeUnstable = cohesionInit - minimalCohesionToBeStable;

% Run landslideViewer. Display cohesion calibrated value map.
%---------------------------------------------------------------------------------------
landslideViewer = LandslideViewer(landslide);
displayClasses = flip([0, 10000, 20000, 30000, 35000, 36000, 37000, 38000, 39000, 39500, 40000]);
displayClasses = [40000, 39000, 37000, 35000, 10000, -1];
displayClasses = [-1, 10000, 20000, 30000, 35000, 40000];
val = nan(size(minimalCohesionDeltaToBeUnstable));
for classIdx = 1:(length(displayClasses) - 1)
    displayClass = minimalCohesionDeltaToBeUnstable <= displayClasses(classIdx + 1) & ...
        minimalCohesionDeltaToBeUnstable > displayClasses(classIdx);
    val(displayClass) = classIdx;
end
    
faultData = load(faultMapFilename).HOPE.Z;
val(~isnan(faultData)) = 7;
caxis = [1 6];
cmap = 'cohesionDeltaClass';
thisTitle = 'Minimal cohesion decrease to destabilize cell (kPa)';
landslideViewer.map(val, caxis, cmap, thisTitle);  



[~, slopesWithAdjacents] = ...
                landslide.grid.getUpstreamDzAndSlopesWithAdjacents();
maxInitSlope = max(slopesWithAdjacents, [], 2)';
val = maxInitSlope;
caxis = [0 90];
cmap = 'dz';
thisTitle = 'slope';
landslideViewer.map(val, caxis, cmap, thisTitle);  

cohesion = 10000;
rock = Rock(grid, cohesion, phi, K, Sc);
    landslide = Landslide(grid, rock);
obj = landslide;

            rock = obj.rock;
H = max(dzWithAdjacents, 0);
Hc = rock.getCulmannHeight(slopesWithAdjacents);
Hr = H ./ Hc;
Hr(find(slopesWithAdjacents < 10)) = 0;
            maxHRatio = max(Hr, [], 2)';
            obj.maxInitSlope = max(slopesWithAdjacents, [], 2)';
                       
            % Determine unstable cells
            unstableCells = find(maxHRatio > 1);
            % sort unstable cells by their ascending elevation MOD Seb 2023-01-12
            [~, ind] = sort(obj.grid.z(unstableCells));
            obj.unstableCells.all = unstableCells(ind);

val = maxHRatio;
caxis = [-8 10];
cmap = 'dz';
thisTitle = 'maxHRatio';
landslideViewer.map(val, caxis, cmap, thisTitle);  


isUnstable = zeros(size(observedDz));
isUnstable(unstableCells) = 1;
val = isUnstable;
caxis = [-1 1];
cmap = 'dz';
thisTitle = 'unstable';
landslideViewer.map(val, caxis, cmap, thisTitle);  

val = max(slopesWithAdjacents, [], 2)';
caxis = [0 20];
cmap = 'dz';
thisTitle = 'slope';
landslideViewer.map(val, caxis, cmap, thisTitle);  




% depositOnly: 1 or 0. If 1, base sources on observed negative dz and
% only run the deposition part of Slipos. In that case, cohesionRange and
% phiRange are not used.
depositOnly = 0;

% Filename of the file where output calibration results are saved.
outputFileName = ['culmann_cohesion_calibration_J20231226.csv'];


faultData = load(faultMapFilename).HOPE.Z;
outputFileNameTmp = '';