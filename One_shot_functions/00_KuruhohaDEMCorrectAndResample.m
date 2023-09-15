%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DEMCorrectAndResample
% Correct DEM and resample to a lower resolution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% 1. Initialization.
%   - Include TopoToolbox (TTB)functions
%   - Initialize parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all; close all;
homeDir = 'C:\Tor\Dev\sebastien-lenard\';
addpath(genpath([homeDir 'topotoolbox-master'])); % includes TopoToolbox

% 2. 2014 DEM (before earthquake)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
beforeDEMFile = [homeDir 'slipos\Seb\0_Data\Dem_2014_1m.tif'];
% DEM before earthquake (2014)
beforeDEM = GRIDobj(beforeDEMFile);

%% DEM correction
% Seems like the 2014 and 2016 do not have the same size. Need to add 2
% rows and 2 columns to the 2014 extent to match the 2016 extent.
beforeDEM.Z(2932:2933, :) = NaN;
beforeDEM.Z = [NaN(2933, 2) beforeDEM.Z];

%% DEM loop on scale /// no loop i=cellsize
%for cs = [10];
cs = 5; % Cell size
beforeDEM = resample(beforeDEM, cs);
beforeDEM.Z = single(beforeDEM.Z);
beforeDEM.name = 'Dem_2014_5m';
GRIDobj2geotiff(beforeDEM, [homeDir 'slipos\Seb\0_Data\Dem_2014_5m.tif']);

% 3. 2016 DEM (after earthquake)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
afterDEMFile = [homeDir 'slipos\Seb\0_Data\Dem_2016_1m.tif'];

% DEM after earthquake (2016)
afterDEM = GRIDobj(afterDEMFile);
tempDEM = beforeDEM;
tempDEM.Z = afterDEM.Z;
afterDEM = resample(tempDEM, cs);
afterDEM.Z = single(afterDEM.Z);
afterDEM.name = 'Dem_2016_5m';
GRIDobj2geotiff(afterDEM, [homeDir 'slipos\Seb\0_Data\Dem_2016_5m.tif']);

% 4. M3C2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
load([homeDir 'slipos\Seb\0_Data\M3C2CORRECTED.mat']);
%VM3C2load = GRIDobj('3D_M3C2_dem_2014.tif');
%load('LAST_Source_DEM.mat');
%VM3C2load.Z (VM3C2load.Z == -9999)  = NaN;
%load('i_unstable_bary.mat');%load('i_unstable_bary_outliners.mat');i_unstable_bary=i_unstable_bary_outliners;

% Elevation change between the 2014 and 2016 DEMs
VM3C20 = M3C2CORRECTED;
%% Compute DEM & drainage network with Topotoolbox
% Resample the 2014 DEM, the 2016 DEM and the elevation change to the
% chosen cell size.
VM3C2 = resample(VM3C20, cs); % resample for cell size (DEM+afterDEM+M3C2)
VM3C2.name = 'VM3C2_5m';
% Force cells having elevation in beforeDEM to be 0 and not NaN
% (for ease of comparison between predicted and observed thickness)
VM3C2.Z(~isnan(beforeDEM.Z) & isnan(VM3C2.Z)) = 0;
save([homeDir 'slipos\Seb\0_Data\VM3C2_5m.mat'], 'VM3C2');