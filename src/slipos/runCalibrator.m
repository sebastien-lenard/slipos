% This script is used to calibrate the model based on observations 
% (here the Kaikōura lidar dataset) and giving a range of cohesion, phi, K and Sc.
% We can also parameter depositOnly if we use the scars observed rather than model
% them.
% The results are stored in a or several csv file(s) (outputfilename). To present the
% results using CalibratorViewer, it is necessary to merge the files in 1 .csv,

% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11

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
homeDir = '/projects/sele7124/MATLAB/Seb/'; %'C:\Tor\Dev\sebastien-lenard\'; % Home directory.
topoToolboxDir = '/projects/sele7124/MATLAB/topotoolbox'; %[homeDir 'topotoolbox-master']; % Topotoolbox directory.
% DEM filename of pre-earthquake landscape.
% NB: Dem_2014_5m.tif generated using KuruhohaDEMCorrectAndResample.m.
demFilename = [homeDir, '0_Data/Dem_2014_5m.tif']; %[homeDir 'slipos\Seb\0_Data\Dem_2014_5m.tif'];
% dz filename of landslide erosion and deposition observed data.
% Keep empty if you want to run the complete Slipos
% Fill in if you only want to run deposition from observed erosion data.
% NB: VM3C2_5m.mat generated using KuruhohaDEMCorrectAndResample.m.
observedDzFilename = [homeDir, '0_Data/VM3C2_5m.mat']; %[homeDir 'slipos\Seb\0_Data\VM3C2_5m.mat'];

% Culmann unstability and erosion parameters:
cohesionRange  = logspace(3, 5, 101); %[1258.92541179417	1318.25673855641	1380.38426460289	1445.43977074593	1513.56124843621	1584.89319246111	1659.58690743756	1737.80082874938	1819.70085860998	1905.46071796325]; %logspace(3, 5, 101); %5000:50000; %7500; %10000:2500:12500; %[5000 10000]; %5000:5000:40000;  %5000:5000 % Range of hillslope cohesion (Pa).
phiRange       = 15:0.5:60;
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
outputFileName = ['slipos_calibration_J20231227.csv'];

% Run Calibration.
%---------------------------------------------------------------------------------------
% NB: Can take a lot of memory and execution time, for a high resolution of cohesions
% and low cohesions, it is advised to either split the runs in smaller range of
% cohesions, or to use a supercomputer cluster.                                 @warning
addpath(genpath(topoToolboxDir));
grid = RasterGrid(demFilename);
observedDzData = load(observedDzFilename);
observedDz = reshape(observedDzData.VM3C2.Z, 1, numel(grid.z));

outputFileNameTmp = arrayfun(@(x) ...
    [outputFileName, '_Coh', num2str(x), '.csv'], cohesionRange, ...
    UniformOutput = false);

parfor cohesionIdx = 1:length(cohesionRange)
    phiRangeB = phiRange(1:end);
    cohesion = cohesionRange(cohesionIdx);
    fprintf('Starting cohesion %d %0f...\n', cohesionIdx, cohesion);
    calibrator = Calibrator(grid, observedDz, cohesion, phiRangeB, ...
                KRange, ScRange, depositOnly);
    calibrator.run(outputFileNameTmp{cohesionIdx});
    fprintf('Done cohesion %d %0f.\n', cohesionIdx, cohesion);
end

% Merge of results files.
%---------------------------------------------------------------------------------------
resultTable = [];
for fileIdx = 1:length(outputFileNameTmp)
    if isfile(outputFileNameTmp{fileIdx})
        if isequal(resultTable, [])
            resultTable = readtable(outputFileNameTmp{fileIdx}, 'Delimiter', ',');
        else
            resultTable = [resultTable; ...
                readtable(outputFileNameTmp{fileIdx}, 'Delimiter', ',')];
        end
        fprintf('Added to resultTable %s.\n', outputFileNameTmp{fileIdx});
    end
end
resultTable = sortrows(resultTable, {'cohesion', 'phi', 'Sc', 'K'});
writetable(resultTable, outputFileName);
fprintf('Done merge results in %s.\n', outputFileName);

% NB: You'll have to delete the unit temporary files manually.
