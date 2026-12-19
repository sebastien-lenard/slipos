% Fault study (Fig. 9a).
% This script is used to study predictions for individual landslide scars vs
% observations 
% (here the Kaikōura lidar dataset) and giving a range of cohesion, phi.
% The results are stored in a or several csv file(s) (outputfilename). To present the
% results using CalibratorViewer, it is necessary to merge the files in 1 .csv,

% author: Sebastien Lenard, Philippe Steer, Benjamin Bruneau, Dimitri Lague
% date: 2024-01-16

clear all; close all;

% 0. Input parameters.
%-----------------------------------------------------------------------------
confFlag = 1; % 1 for windows laptop, 2 for supercomputer.
calculateParametersForIndividualLandslides = 0; % 1: first time when we want to
  % calculate the parameters, 0: calculation was previously done, we retrieve the
  % parameters C and phi from a file just for display.
if confFlag == 1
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
    faultMapFilename = [homeDir 'slipos\Seb\0_Data\HOPEfault.mat']; % Fault map.
else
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
    faultMapFilename = [homeDir '0_Data/HOPEfault.mat']; % Fault map.
end

% Culmann unstability and erosion parameters:
cohesionRange  = [2, 5:5:40] * 1000; % Range of hillslope cohesion (Pa).
phiRange       = 5:5:60; % Range of internal friction angle (degrees).
K = 1; % unused but necessary to instantiate rock.
Sc = 1; % unused but necessary to instantiate rock.

% Filename of the file where output calibration results are saved.
outputFileName = ['slipos_individual_J20240116.csv'];



% Loading data and initialization...
%---------------------------------------------------------------------------------------
addpath(genpath(topoToolboxDir));
grid = RasterGrid(demFilename);
observedDzGridObj = load(observedDzFilename).VM3C2;
observedDz = reshape(observedDzGridObj.Z, 1, numel(grid.z));
faultGridObj = load(faultMapFilename).HOPE; 
faultData = faultGridObj.Z; % Maps the fault with Z field = -500.


% Calcul de la distance euclidienne a la faille avec pdist2()
%---------------------------------------------------------------------------------------
% unique(faultGridObj.Z(~isnan(faultGridObj.Z)));

[x y] = getcoordinates(grid.gridObj, 'matrix'); % getcoordinates() in Topotoolbox.
faultX = x(faultGridObj.Z == -500);
faultY = y(faultGridObj.Z == -500);
% plot(faultX, faultY);

xx = reshape(x, numel(x), 1);
yy = reshape(y, numel(y), 1);

distanceToFault = pdist2([faultX faultY], [xx yy], 'euclidean' , Smallest = 1);
    % pairwise smallest distances.
    
distanceToFault = reshape(distanceToFault, size(x));


% Recalculer phi max pour declencher le glissement de terrain par individuel landslide observe
%-----------------------------------------------------------------------------

% NOT SURE WHAT I SHOULD DO FOR THIS ITEM?



%-----------------------------------------------------------------------------

% 2. Segmentation of observed landslides.
% And statistics on number of scars/deposits and volumes.
%---------------------------------------------------------------------------------------
% -> identifie les glissements.
    % avec une fonction connected components : bwlabel().
    % boucle for donnant matrice pour chaque landslide liste des indices
    %    indobs
isObsSource = (observedDzGridObj.Z < 0);
[obsLandslideIdMap, obsLandslideNb] = bwlabel(isObsSource, 8);
    % obsLandslideIdMap: Matrix with values representing identification of individual
    %   landslides. Connectivity including diagonals (8).


   
obsLandslideSourceVolume = - sum(observedDz(observedDz < 0)) * 5 * 5;
  % Total source/scar volume in m3.
    
isObsDeposit = (observedDzGridObj.Z > 0);
[obsDepositIdMap, obsDepositNb] = bwlabel(isObsDeposit, 8);

obsLandslideDepositVolume = - sum(observedDz(observedDz > 0)) * 5 * 5;
  % Total deposit volume in m3.
  
    
% Determining the pixel indices for each observed landslide and the mean distance
% between each observed landslide and the fault.
indicesPerObsLandslide = cell(1);
landslideMeanDistanceToFault = [];
for landslideIdx = 1:obsLandslideNb
    indicesPerObsLandslide{landslideIdx} = find(obsLandslideIdMap == landslideIdx);
    landslideMeanDistanceToFault(landslideIdx) = ...
        mean(distanceToFault(indicesPerObsLandslide{landslideIdx}));
end

if calculateParametersForIndividualLandslides
    % 3. Run Slipos scar models and save output.
    %-----------------------------------------------------------------------------------
    % We limit the run to the determination of scars, using a wide range of cohesion
    % deltas and phis. The goal is to determine what is the minimal cohesion necessary
    % to destabilize at least one pixel of the observed landslide.
    % We divide the run in several sub-runs by gathering several sets of cohesions and
    % phis
    % for execution/perfomance reasons.


    % Determining the intemediary output filePaths for each group of cohesions/phis
    paramGroups = [[]]; % Parameter, each row: a vector cohesion phi
    outputFileNameTmp = {}; % Intermediary output filePaths.
    for cohesionIdx = 1:length(cohesionRange)
        for phiIdx = 1:length(phiRange)
            paramGroups(end + 1, :) = [cohesionRange(cohesionIdx), phiRange(phiIdx)];
            outputFileNameTmp{end + 1} = [outputFileName, '_Coh', ...
                num2str(cohesionRange(cohesionIdx)), '_Phi', ...
                num2str(phiRange(phiIdx)), '.csv'];
        end
    end

    % Running models for each group of cohesions/phis.
    % Here you need to change 53:54 into the indices of the cohesions/phis you want to
    % run.
    % Each group output is saved in the intermediary output filePaths.
    parfor paramGroupIdx = 1:size(paramGroups, 1)
        cohesion = paramGroups(paramGroupIdx, 1);
        phi = paramGroups(paramGroupIdx, 2);
        fprintf('Starting param group %d...\n', paramGroupIdx);
        headers = {'cohesion', 'phi', 'landslideId', 'meanDistanceToFault', ...
            'observedCellsNb', 'predictedCellsNb'};
        writecell(headers, outputFileNameTmp{paramGroupIdx});
            
        grid = RasterGrid(demFilename);
        rock = Rock(grid, cohesion, phi, K, Sc);
        landslide = Landslide(grid, rock);
        % Launch Slipos scar-only model...
        landslide.calcUnstableCells();
        landslide.calcErosion();
        % Save predicted/observed proportion results.
        indicesOfPredictedSources = find(~isnan(landslide.sources.dzForAllCells) & ...
            landslide.sources.dzForAllCells > 0);% indices of predicted scar pixels.
        for landslideIdx = 1:obsLandslideNb
            [~, ~, intersectIndicesInObservedIndices] = ...
                intersect(indicesOfPredictedSources, ...
                    indicesPerObsLandslide{landslideIdx});
            writematrix([cohesion, phi, landslideIdx, ...
                landslideMeanDistanceToFault(landslideIdx), ...
               length(indicesPerObsLandslide{landslideIdx}), ...
               length(intersectIndicesInObservedIndices)], ...
               outputFileNameTmp{paramGroupIdx}, 'WriteMode', 'append');
        end
        fprintf('Done param group %d.\n', paramGroupIdx);
    end

    % Merge of result output files into outputFileName.
    %-----------------------------------------------------------------------------------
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
    writetable(resultTable, outputFileName);
    fprintf('Done merge results in %s.\n', outputFileName);
end


% 4. Generation of Fig. 9.a. Plot cohesion vs phi with individual landslide curves
%---------------------------------------------------------------------------------------
% Can be run independently from above, after setting directories and fileNames
% (in 0. above).
resultTable = readtable([homeDir, 'slipos\Seb\9_Results\', outputFileName]);
obsLandslideNb = numel(unique(resultTable.landslideId)); % 489.
obsLandslideSourceVolume = - sum(observedDz(observedDz < 0)) * 5 * 5;
obsLandslideDepositVolume = sum(observedDz(observedDz > 0)) * 5 * 5;
% interpolation results
targetCohesion = (2:1:40) * 1000;
targetCohesionDelta = 40000 - targetCohesion;
targetPhi = 5:1:60;
threshold = 0.75;
xOfContour = {};
yOfContour = {};
for landslideIdx = 1:obsLandslideNb
    thisTable = resultTable(resultTable.landslideId == landslideIdx, :);
    thisMatrix = griddata(thisTable.phi, thisTable.cohesion,  ...
        thisTable.predictedCellsNb./thisTable.observedCellsNb, ...
        targetPhi', targetCohesion);
    % imagesc(thisMatrix);
    [xyOfContour, thisContour] = ...
        contour(targetPhi', targetCohesionDelta, thisMatrix, ...
        [threshold threshold]);
    xOfContour{landslideIdx} = xyOfContour(1, :);
    yOfContour{landslideIdx} = xyOfContour(2, :);
end  

% color in function of distance mean.
cmap = colormap(jet(10000));
%distanceRange = linspace(0, max(resultTable.meanDistanceToFault), size(cmap, 1));
distanceRange = linspace(0, 500, size(cmap, 1)); % 500: to get a contrast in colors.

for landslideIdx = 1:obsLandslideNb
    [~, indexOfDistance] = ...
        min(abs(distanceRange - resultTable.meanDistanceToFault(landslideIdx)));
    colorForLandslide(landslideIdx, 1:3) = cmap(indexOfDistance, 1:3);
end

figure(); % Fig. 11.
hold on;
for landslideIdx = obsLandslideNb:-1:1
    if ~isempty(xOfContour{landslideIdx}) & ~isempty(yOfContour{landslideIdx})
        plot(xOfContour{landslideIdx}(1, 2:end), ...
            yOfContour{landslideIdx}(1, 2:end) / 1000, ...
            Color = colorForLandslide(landslideIdx, 1:3));
    end
end
xlabel('phi (°)');
ylabel('cohesionDelta (kPa)');
xlim([15, 60]);
colormap(jet(10000));
colorbar; % doesn't display the full range of colors, don't know why???         @tocheck
% The colorbar values are to be multiplied by 500 (max(distanceRange)).


% 5. Generation of Fig. 9.b. Map of individual landslide colored by C for phi = 30.
%---------------------------------------------------------------------------------------
phiFixed = 30;
resultTableForPhiFixed = resultTable(resultTable.phi == phiFixed, :);
resultTableForPhiFixed = sortrows(resultTableForPhiFixed, {'landslideId', 'predictedCellsNb', 'cohesion'}, {'ascend', 'ascend', 'descend'});
resultTableForPhiFixed = innerjoin(resultTableForPhiFixed, groupsummary(resultTableForPhiFixed, 'landslideId', 'sum', 'predictedCellsNb'));

resultTableForPhiFixedNoPred = resultTableForPhiFixed(resultTableForPhiFixed.predictedCellsNb == 0 & resultTableForPhiFixed.sum_predictedCellsNb == 0 & resultTableForPhiFixed.cohesion == 2000, :);
resultTableForPhiFixedNoPred.deltaCohesion(:) = 40000;
resultTableForPhiFixedNoPred= removevars(resultTableForPhiFixedNoPred, {'cohesion', 'phi', 'GroupCount', 'sum_predictedCellsNb'});


resultTableForPhiFixedPred = resultTableForPhiFixed(resultTableForPhiFixed.predictedCellsNb ~= 0 & resultTableForPhiFixed.sum_predictedCellsNb ~= 0, :);
groupMinpredictedCellsNb = groupsummary(resultTableForPhiFixedPred, 'landslideId', 'min', 'predictedCellsNb');
resultTableForPhiFixedPred = innerjoin(resultTableForPhiFixedPred, groupMinpredictedCellsNb, LeftKeys = {'landslideId', 'predictedCellsNb'}, RightKeys = {'landslideId', 'min_predictedCellsNb'});
groupMaxCohesion = groupsummary(resultTableForPhiFixedPred, 'landslideId', 'max', 'cohesion');
resultTableForPhiFixedPred = innerjoin(resultTableForPhiFixedPred, groupMaxCohesion, LeftKeys = {'landslideId', 'cohesion'}, RightKeys = {'landslideId', 'max_cohesion'});
resultTableForPhiFixedPred.deltaCohesion(:) = 40000 - resultTableForPhiFixedPred.cohesion(:);
resultTableForPhiFixedPred= removevars(resultTableForPhiFixedPred, {'cohesion', 'phi', 'GroupCount_resultTableForPhiFixedPred', 'sum_predictedCellsNb', 'GroupCount_groupMinpredictedCellsNb', 'GroupCount'});

resultTableForPhiFixed = [resultTableForPhiFixedNoPred; resultTableForPhiFixedPred];
resultTableForPhiFixed= sortrows(resultTableForPhiFixed, {'landslideId'}, {'ascend'});

% genere map en colorant pixel par deltaCohesion
minimalCohesionDecreaseMap = nan(size(obsLandslideIdMap));
for resultIdx = 1:height(resultTableForPhiFixed)
  minimalCohesionDecreaseMap( ...
    obsLandslideIdMap == resultTableForPhiFixed.landslideId(resultIdx)) = ...
    resultTableForPhiFixed.deltaCohesion(resultIdx);
end

% Not important but used by the class/method LandslideViewer:
% Parameters derived from the best fit (obtained by runCalibrator):
% Culmann unstability and erosion parameters:
cohesion  = 2000; %1047.129; 2024-01-15 %1000;%4000;  % Hillslope cohesion (Pa).
phi       = 30; %43.5; %18.5;  2024-01-15 %20.5; %41.5;  % Internal friction angle (degrees).

% Deposition parameters:
K         = 0.1585; % Minimal deposit thickness (m).
Sc        = 16.; % Angle of repose in degrees.
rock = Rock(grid, cohesion, phi, K, Sc);
landslide = Landslide(grid, rock);
landslideViewer = LandslideViewer(landslide);

dz = minimalCohesionDecreaseMap;
faultGridObj = load(faultMapFilename).HOPE;
faultData = faultGridObj.Z; 
dz(~isnan(faultData)) = -2;
% dz(dz > 0) = changem(dz(dz > 0), landslideCohesionDeltaForPhi, 1:489);
dz(dz > 0) = dz(dz > 0) / 1000;

caxis = [-2 40];
cmap = DisplayTools.createcolormap( ...
    40, ...
    LandslideViewer.dzColors.negative.low, LandslideViewer.dzColors.negative.high, LandslideViewer.dzColors.positive.low, LandslideViewer.dzColors.positive.high); 
cmap = cat(1, [0 0 0] / 255, ...
    [160 160 160] / 255, cmap);

thisTitle = ['Required cohesion drop for phi = ', num2str(phi), '°'];
landslideViewer.map(dz, caxis, cmap, thisTitle);   



% 4. Generation of Fig. 10.b. Map of individual landslide colored by C for various
% phis. Not sure it's used 2025-04-30.
%---------------------------------------------------------------------------------------
phi = 15;
landslideCohesionDeltaForPhi = -1 * ones([1, obsLandslideNb]);
    % 100000 arbitrary not to take 0.
for landslideIdx = 1:obsLandslideNb
    idxForThisPhi = find(xOfContour{landslideIdx} == phi);
    if ~isempty(idxForThisPhi)
        landslideCohesionDeltaForPhi(landslideIdx) = ...
            yOfContour{landslideIdx}(idxForThisPhi(1));
    end
end  
  % NB: there can occasionally be several delta cohesion for one given phi.

% Not important but used by the class/method LandslideViewer:
% Parameters derived from the best fit (obtained by runCalibrator):
% Culmann unstability and erosion parameters:
cohesion  = 2000; %1047.129; 2024-01-15 %1000;%4000;  % Hillslope cohesion (Pa).
%phi       = 43.5; %18.5;  2024-01-15 %20.5; %41.5;  % Internal friction angle (degrees).

% Deposition parameters:
K         = 0.1585; % Minimal deposit thickness (m).
Sc        = 16.; % Angle of repose in degrees.
rock = Rock(grid, cohesion, phi, K, Sc);
landslide = Landslide(grid, rock);
landslideViewer = LandslideViewer(landslide);

dz = obsLandslideIdMap;
faultGridObj = load(faultMapFilename).HOPE;
faultData = faultGridObj.Z; 
dz(~isnan(faultData)) = -2;
dz(dz > 0) = changem(dz(dz > 0), landslideCohesionDeltaForPhi, 1:489);
dz(dz > 0) = dz(dz > 0) / 1000;

caxis = [-2 40];
cmap = DisplayTools.createcolormap( ...
    40, ...
    LandslideViewer.dzColors.positive.low, LandslideViewer.dzColors.positive.high); 
cmap = cat(1, [0 0 0] / 255, ...
    [160 160 160] / 255, cmap);

thisTitle = ['Required cohesion for phi = ', num2str(phi), '°'];
landslideViewer.map(dz, caxis, cmap, thisTitle);   








plot(xc(1,2:end),xc(2,2:end),'-k')


thisTable.aboveThreshold = zeros(size(thisTable, 1), 1);
thisTable.aboveThreshold( thisTable.predictedCellsNb./thisTable.observedCellsNb ...
    >= threshold) = 1;



>> scatter(thisTable.phi, thisTable.cohesion ,30,  thisTable.predictedCellsNb./thisTable.observedCellsNb,'fill');colorbar;
>> figure
>> imagesc(obsLandslideIdMap);

% 1. Crop band autour de la fialle, choisir distance
I = zeros();
I(dd < 300) = 1;
crop topotolle
    crop(DEM, I);
    
    
imagsc(obsLandslideIdMap);

% 3. decider a partir de combien de points considere glissement rompu. 50%
    % tester recoupement.
   
    
    apres chaque simu. predictedDz
    indmod = find(predictedDz < 0) % scars
    for i=1:n
        [c, imod, iobs] = intersect(indmod, indobs)
        if number iobs > 0.5 * number indobs{i}
        
    end    
    
    
        %  killer le runout pour la simu.
    
    stocker pour chaque glissement phi dc, stocke prop surface rompue.

% 4 explorer range parametres de 5 en 5

% 5. presentation dc vs phi avec phi max pour chaque landslide.





% Crop des deux glissements de terrain
%-----------------------------------------------------------------------------
theseFilenames = {demFilename, observedDzFilename, faultMapFilename};
theseGridObjs = [grid.gridObj, observedDzGridObj, faultGridObj];
theseLabels = {'', 'VM3C2', 'HOPE'};

landslideFocuses = {'left', 'mid', 'right'};

for focusIdx = 1:length(landslideFocuses)
    thisFocus = landslideFocuses{focusIdx};
    mask = createmask(grid.gridObj);
    for gridObjIdx = 1:length(theseGridObjs)
        thisGridObj = theseGridObjs(gridObjIdx);
        thisFilename = theseFilenames{gridObjIdx};
        cropGridObj = crop(thisGridObj, MASK, NaN);
        if thisFilename(end - 3:end) == '.tif'
            GRIDobj2geotiff(cropGridObj, replace(thisFilename, {'.tif'}, {['_', ...
                thisFocus, '.tif']}));
        elseif thisFilename(end - 3:end) == '.mat'
            thisLabel = theseLabels{gridObjIdx};
            thisStruct = struct();
            thisStruct.(thisLabel) = cropGridObj;
            save(replace(thisFilename, '.mat', ['_', ...
                thisFocus, '.mat']), '-struct', 'thisStruct', '-v7.3');
        end
    end
end


fault bloom massey 2022


optimisation globale: plutot montrer 3 modeles
    - point d'optimisation dC = 35 phi =40
    - dC 20 kPA et phi = 30
    - dC 10 kPA et phi = 25
    
    garder phi = 25 et dC = 35
    
    contrainte sur la pente modale ki est d environ 30, donc on peut difficilement avoir moins en phi?
    
    phi ref = 28
    deltaC background vs deltaC fault
    lambdaC : 1 km (Bloom) essayer 200 m
    
    ou autre approche on prend les 2 glissements de terrain u'on n'arrive pas amodeliser et on itere pour trouver une solution minimale a partir de lauelle ca tombe