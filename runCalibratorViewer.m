% This script allows to view the results of calibration previously obtained
% and stored in a csv file by the script runCalibrator.m

clear all; close all;

% Input parameters.
%-----------------------------------------------------------------------------
homeDir = 'C:\Tor\Dev\sebastien-lenard\'; % Home directory.

% Filename of the file where calibration results are saved.
calibratorFilename = ['slipos_calibration_all_221216170949.csv'];

% Run CalibrationViewer for deposits only.
%-----------------------------------------------------------------------------

calibratorViewer = CalibratorViewer(calibratorFilename);

xName = 'phi'; %'Sc';
yName = 'cohesion'; %'K';
zName = 'depositRMSE';
cmap = flipud(jet);
thisTitle = 'RMSE deposits only';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'depositME';
cmap = flipud(jet);
thisTitle = 'ME deposits only';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'depositF1';
cmap = jet;
thisTitle = 'F1-score deposits only';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'depositF1OnRMSE';
cmap = jet;
thisTitle = 'F1-score/RMSE deposits only';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'depositF1OnME';
cmap = jet;
thisTitle = 'F1-score/ME deposits only';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);


%-----------------------------------------------------------------------------
%-----------------------------------------------------------------------------

% Run CalibrationViewer for sources and deposits (full-Slipos).
%-----------------------------------------------------------------------------

calibratorViewer = CalibratorViewer(calibratorFilename);

xName = 'phi';
yName = 'cohesion';
zName = 'RMSE';
cmap = flipud(jet);
thisTitle = 'RMSE sources and deposits';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'F1';
cmap = jet;
thisTitle = 'F1-score sources and deposits';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);

zName = 'F1OnRMSE';
cmap = jet;
thisTitle = 'F1-score/RMSE sources and deposits';
calibratorViewer.imageOf3Variables(xName, yName, zName, cmap, thisTitle);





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