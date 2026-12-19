% This script allows to view the results of calibration previously obtained
% and stored in a csv file by the script runCalibrator.m. 
% Fig. 4.

% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11

%{
    % deposit-only:
    calibratorFilename = ['slipos_calibration_deposit_230311143042.paper.csv'];
    
    % full slipos:
    - With Hr = 0 for each slope below phi. NB: this cancels too many unstable cells.
    calibratorFilename = ['slipos_calibration_J20231223.csv'];
    - With Hr = 0 for cells having slope below Rock.minSlopeForUnstableCell = 7 degrees
    (not considered unstable). NB: 7 is arbitrary and can change according settings.
    calibratorFilename = ['slipos_calibration_J20231226.csv'];
    - With Hr = 0 for cells having slope below phixfactor, factor = 1/5.7.
    (not considered unstable). NB: 5.7 is arbitrary and can change according settings.
    calibratorFilename = ['slipos_calibration_J20231227.csv'];
%}

clear all; close all;

% Input parameters.
%---------------------------------------------------------------------------------------
homeDir = 'C:\Tor\Dev\sebastien-lenard\'; % Home directory.
modelingSetIdx = 2; % 1 if deposit only set of models, 2 if full slipos set of models.

calibratorFilenames = ...
    {'9_Results\slipos_calibration_deposit_230311143042.paper.csv', ...
    '9_Results\slipos_calibration_J20231223.csv'};
titlesForSetOfModels = {'deposits only', 'full-Slipos'};
xNames = {'Sc', 'phi'};
yNames = {'K', 'cohesionDelta'};
axisPropertiesList = [ ...
    struct(yMax = 1, yMinorTickValues = [0.05:0.05:1], ...
        yTicks = [0.01, 0.1:0.1:1], yTickLabels = [0.01, 0.1:0.1:1]), ...
    struct(yMax = 40000, yMinorTickValues = [1:1:40] * 1000, ...
        yTicks = [1, 10:10:40] * 1000, yTickLabels = [1, 10:10:40])];

% Filename of the file where calibration results are saved.
calibratorFilename = calibratorFilenames{modelingSetIdx};
% Part of the title for the set.
titleForSetOfModels = titlesForSetOfModels{modelingSetIdx};

cohesionInit = 40000; % Initial (pre-earthquake) cohesion in kPa.
depositRMSECapMax = 10000;%2.5; % We cap to improve visibility.
RMSECapMax = 5;%2.5; % We cap to improve visibility.

% Run CalibrationViewer (Fig. 5, 7).
%---------------------------------------------------------------------------------------
% NB: We run only for the scores on deposits for the 2 sets of models.
calibratorViewer = CalibratorViewer(calibratorFilename, cohesionInit, ...
    depositRMSECapMax, RMSECapMax);
if modelingSetIdx == 1
    zNames = {'depositRMSECapped', 'depositF1', 'depositF1OnRMSE'}; 
    titleOfCharts = cellfun(@(x) [x, ' ', titleForSetOfModels], ...
        {'RMSE deposits', 'F1-score deposits', 'F1-score/RMSE deposits'}, ...
        'UniformOutput', false); 
elseif modelingSetIdx == 2
    zNames = {'RMSECapped', 'F1', 'F1OnRMSE'};
    titleOfCharts = cellfun(@(x) [x, ' ', titleForSetOfModels], ...
    {'RMSE sources and deposits', ...
     'F1-score sources and deposits', 'F1-score/RMSE sources and deposits'}, ...
     'UniformOutput', false); 
end    
    % Additional vars: 'depositME', 'depositF1OnME'.
    % For sources and deposits (full-Slipos): 'RMSE, F1, F1OnRMSE'
    % Additional titles: 'ME', 'F1-score/ME'.
    % For sources and deposits (full-Slipos): 'RMSE sources and deposits',
    % 'F1-score sources and deposits', 'F1-score/RMSE sources and deposits'.
colorMaps = [2, 1, 1]; % 2 1.

xName = xNames{modelingSetIdx};
yName = yNames{modelingSetIdx};

for zIdx = 1:length(zNames)
    zName = zNames{zIdx};
    if colorMaps(zIdx) == 2
        cmap = flipud(jet);
    else
        cmap = jet;
    end
    thisTitle = titleOfCharts{zIdx};
    calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle, ...
        axisPropertiesList(modelingSetIdx));
end



% Run CalibratorViewer for full Slipos.
%-----------------------------------------------------------------------------

dataTable = calibratorViewer.dataTable(1:end, 1:end); % copy

K = 0.1802095;
Sc = 15.;

calibratorViewer.dataTable = dataTable(find(dataTable.('K') == K & dataTable.('Sc') == Sc), :);
xName = 'phi';
yName = 'cohesion';
zName = 'F1';
cmap = jet;
thisTitle = 'F1-score sources and deposits';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);


xName = 'cohesion';
yName = 'phi';
zName = 'K';
cName = 'F1';
cmap = colormap(jet);
data = calibratorViewer.dataTable;
data1 = data(data.Sc == 15, :);
figure;
f1ind = ceil((data1.(cName) + 0.001) ./ max(data1.(cName) + 0.001) .* size(cmap, 1));
scatter3(data1.(xName), data1.(yName), data1.(zName), 20, cmap(f1ind, :), 'filled'); %data1.(cName)
xlabel('cohesion');
ylabel('phi');
zlabel('K');
set(gca, 'ZScale','log', 'ZDir', 'normal');
colorbar;











fig = 1;
figure(fig);
fig = fig + 1;
colormap(flipud(jet));
imagesc([phistaticRange(1) phistaticRange(length(phistaticRange))], [cRange(1) cRange(length(cRange))], RMSE);
colorbar;
title('Eroded source thickness relative RMSE');
xlabel('Phi in °');
ylabel('C in kPa');
set(gca,'YScale','log', 'YDir', 'normal');
%ylim([1e-1 2*1e1]);

figure(fig);
fig = fig + 1;
colormap(jet);
imagesc([phistaticRange(1) phistaticRange(length(phistaticRange))], [cRange(1) cRange(length(cRange))], F1);
colorbar;
title('Source presence relative F1-score');
xlabel('Phi in °');
ylabel('C in kPa');
set(gca,'YScale','log', 'YDir', 'normal');


figure(fig);
fig = fig + 1;
colormap(jet);
imagesc([phistaticRange(1) phistaticRange(length(phistaticRange))], [cRange(1) cRange(length(cRange))], F1_RMSE);
colorbar;
title('Source relative F1 score / RMSE ratio');
xlabel('Phi in °');
ylabel('C in kPa');
set(gca,'YScale','log', 'YDir', 'normal');
