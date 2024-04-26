% Fault study.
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
phiRange       = 5:5:30; % Range of internal friction angle (degrees).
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

% 2. segmentation des glissements observes 
%---------------------------------------------------------------------------------------
% -> identifie les glissements.
    % avec une fonction connected components : bwlabel().
    % boucle for donnant matrice pour chaque landslide liste des indices
    %    indobs
isLandslide = (observedDzGridObj.Z < 0);
[obsLandslideIdMap, obsLandslideNb] = bwlabel(isLandslide, 8);
    % obsLandslideIdMap: Matrix with values representing identification of individual
    %   landslides. Connectivity including diagonals (8).
    
% Determining the pixel indices for each observed landslide and the mean distance
% between each observed landslide and the fault.
indicesPerObsLandslide = cell(1);
landslideMeanDistanceToFault = [];
for landslideIdx = 1:obsLandslideNb
    indicesPerObsLandslide{landslideIdx} = find(obsLandslideIdMap == landslideIdx);
    landslideMeanDistanceToFault(landslideIdx) = ...
        mean(distanceToFault(indicesPerObsLandslide{landslideIdx}));
end

% 3. Run Slipos scar models and save output.
%---------------------------------------------------------------------------------------
% Here we limit the run to the determination of scars, using a wide range of cohesion
% deltas and phis. The goal is to determine what is the minimal cohesion necessary
% to destabilize at least one pixel of the observed landslide.
% We divide the run in several sub-runs by gathering several sets of cohesions and phis
% for execution/perfomance reasons.

% Determining the intemediary output filePaths for each group of cohesions/phis
paramGroups = [[]]; % Parameter, each row: a vector cohesion phi
outputFileNameTmp = {}; % Intermediary output filePaths.
for cohesionIdx = 1:length(cohesionRange)
    for phiIdx = 1:length(phiRange)
        paramGroups(end + 1, :) = [cohesionRange(cohesionIdx), phiRange(phiIdx)];
        outputFileNameTmp{end + 1} = [outputFileName, '_Coh', ...
            num2str(cohesionRange(cohesionIdx)), '_Phi', num2str(phiRange(phiIdx)), ...
            '.csv'];
    end
end

% Running models for each group of cohesions/phis.
% Here you need to change 53:54 into the indices of the cohesions/phis you want to run.
% Each group output is saved in the intermediary output filePaths.
parfor paramGroupIdx = 53:54 % size(paramGroups, 1)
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
writetable(resultTable, outputFileName);
fprintf('Done merge results in %s.\n', outputFileName);


% 4. Generation of the figure.
%---------------------------------------------------------------------------------------
% Can be run independently from above, after setting directories and fileNames
% (in 0. above).
resultTable = readtable([homeDir, 'slipos\Seb\9_Results\', outputFileName]);
obsLandslideNb = numel(unique(resultTable.landslideId));
% interpolation results
targetCohesion = (2:1:40) * 1000;
targetCohesionDelta = 40000 - targetCohesion;
targetPhi = 5:1:30;
threshold = 0.75;
xOfContour = {};
yOfContour = {};
for landslideIdx = 1:obsLandslideNb
    thisTable = resultTable(resultTable.landslideId == landslideIdx, :);
    thisMatrix = griddata(thisTable.phi, thisTable.cohesion,  ...
        thisTable.predictedCellsNb./thisTable.observedCellsNb, ...
        targetPhi', targetCohesion);
    % imagesc(thisMatrix);
    [xyOfContour, ~] = contour(targetPhi', targetCohesionDelta, thisMatrix, ...
        [threshold threshold]);
    xOfContour{landslideIdx} = xyOfContour(1, :);
    yOfContour{landslideIdx} = xyOfContour(2, :);
end  

% color in function of distance mean.
cmap = colormap(jet(10000));
%distanceRange = linspace(0, max(resultTable.meanDistanceToFault), size(cmap, 1));
distanceRange = linspace(0, 250, size(cmap, 1));

for landslideIdx = 1:obsLandslideNb
    [~, indexOfDistance] = ...
        min(abs(distanceRange - resultTable.meanDistanceToFault(landslideIdx)));
    colorForLandslide(landslideIdx, 1:3) = cmap(indexOfDistance, 1:3);
end


figure();
hold on;
for landslideIdx = 1:obsLandslideNb
    if ~isempty(xOfContour{landslideIdx}) & ~isempty(yOfContour{landslideIdx})
        plot(xOfContour{landslideIdx}(1, 2:end), yOfContour{landslideIdx}(1, 2:end), ...
            Color = colorForLandslide(landslideIdx, 1:3));
    end
end
xlabel('phi (°)');
ylabel('cohesionDelta (kPa)');
xlim([5, 30]);
colorbar; % doesn't display the full range of colors, don't know why???         @tocheck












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
