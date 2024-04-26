%-----------------------------------------------------------------------------
% Class LandslideViewer displays figures related to the output of a Landslide
% object.
% NB: requires topotoolbox to work class GRIDObj and function imageschs
% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11
%-----------------------------------------------------------------------------
classdef LandslideViewer < handle
    properties
        landslide   % Landslide object.
        currentFigId   % int. Id of the current figure to be displayed.
        colorMaps   % struct. List of available colormaps.
                    % Fields:
                    % confusionMatrix: array(float, dim:2).
                    % confusionMatrixWoUndetermined: array(float, dim:2).
                    % dz: array(float, dim:2).
                    % slopeDepositDz: array(float, dim:2).
    end
    properties(Constant)
        % map hillshade parameters
        hillshade = struct('medfilt', true, ...  % used by imageschs.
            'altitude', 90, ...    % used by imageschs.
            'exaggerate', 0.7);   % used by imageschs.
        % colors used to build dz colormaps, with color range for negative values,
        % zero values, and positive values. 
        dzColors = struct( ...
                'negative', struct(...
                'low', [0 0 153] / 255, ...    % blue dark to light colors.
                'high', [0 255 255] / 255), ...
                'zero', [1 1 1], ...
                'positive', struct( ...
                'low', [255 255 102] / 255, ... % red light to dark colors.
                'high', [255 0 0] / 255), ...
                'colorCount', 245);             % number of colors, should be odd number.
    end
    methods
        function obj = LandslideViewer(landslide)
            % Configure the object that displays the properties of the landslide
            % object.
            %
            % Parameters
            % ----------
            % landslide: Landslide object.
            obj.landslide = landslide;
            obj.currentFigId = length(findobj('type', 'figure'));
            colors = obj.dzColors;
            
            obj.colorMaps.confusionMatrix = [0 128 255; ... % 1. True positive, blue.
                255 255 255; ...                    % 2. True negative, white.
                255 51 51; ...                        % 3. False positive, red.
                255 153 51; ...                     % 4. False negative, orange.
                32 32 32] / 255;                % 5. Undetermined, black.
            
            obj.colorMaps.confusionMatrixWFault = [0 128 255; ... % 1. True positive, blue.
                255 255 255; ...                    % 2. True negative, white.
                255 51 51; ...                        % 3. False positive, red.
                255 153 51; ...                     % 4. False negative, orange.
                32 32 32; ...                       % 5. Undetermined, black.
                36 36 36] / 255;                    % 6. Fault, grey.
            
            obj.colorMaps.confusionMatrixWoUndetermined = ...
                [0 128 255; ...                       % 1. True positive, blue.
                255 255 255; ...                    % 2. True negative, white.
                255 51 51; ...                        % 3. False positive, red.
                255 153 51] / 255;                  % 4. False negative, orange.
            
            % blue dark to light colors.
            cmap1 = DisplayTools.createcolormap( ...
                (colors.colorCount - 1) /2, ...
                colors.negative.low, colors.negative.high);
            % red light to dark colors.
            cmap2 = DisplayTools.createcolormap( ...
                (colors.colorCount - 1) /2, ...
                colors.positive.low, colors.positive.high); 
            obj.colorMaps.dz = cat(1, cmap1, colors.zero, cmap2);
            
            obj.colorMaps.cohesionDeltaClass = [238 254 255; ... % 1. > 39500, light blue.
                252 231 250; ...                    % 2. > 39000, light blue-purple.
                255 153 51; ...                        % 3. >38000, light orange.
                255 0 0; ...                       % 5. > 9, red.
                36 36 36] / 255;                    % 6. Fault, grey.
                
                %255 51 153; ...                     % 4. > 30000, fuschia.
            
            obj.colorMaps.slopeDepositDz = ...
                [255 255 255; ...                      
                255 255 153; ...                    
                255 204 153; ...
                255 178 102; ...                
                255 102 102] / 255;  
        end
        
        function fig = createFigure(obj)
            % Create new figure object            
            obj.currentFigId = obj.currentFigId + 1;
            fig = figure(obj.currentFigId);
        end
        
        function fig = map(obj, val, caxis, cmap, thisTitle)
            % Parameters
            % ----------
            % val: vect(float or int). Value to display.
            % caxis: vect(float). Colorbar scale.
            % cmap: char. Colormap (field of this object.colorMaps).
            % thisTitle: char. Title of the figure.
            %
            % Return
            % ------
            % fig: Figure object. Displays value on hillshade over the landscape grid. 
            fig = obj.createFigure();
            grid = obj.landslide.grid;
            val = reshape(val, [grid.rowCount, grid.colCount]);
            imageschs(grid.gridObj, ...
                DisplayTools.convertZeroToNaN(val, 'single'), ...
                    'caxis', caxis, ...
                    'colormap', obj.colorMaps.(cmap), ...
                    'medfilt', obj.hillshade.medfilt, ...
                    'altitude', obj.hillshade.altitude, ...
                    'exaggerate', obj.hillshade.exaggerate);
            title(thisTitle);
            xlabel('East distance (m)');
            ylabel('North distance (m)')
        end
        
        function fig = cumulativeHistogram(obj, slope, val, groups, thisTitle, ...
            thisXLabel, thisYLabel)
            % Parameters
            % ----------
            % val: vect(float). Value to display.
            % groups: vect(float). Each value for which a histogram is built. E.g.
            %   [1 2] built a first histo for values < 1, and an overlaying 
            %   second histo for values <= 2
            % thisTitle: char. Title of the figure.
            % thisXLabel: char. X-axis title.
            % thisYLabel: char. Y-axis title.
            %
            % Return
            % ------
            % fig: Figure object. Displays value on a histogram.
            % Colormap
                        
            cmap = obj.colorMaps.slopeDepositDz;
            
            fig = obj.createFigure();
            for i = 1:numel(groups)                
                thisSlope = repmat(slope, 1);
                thisSlope(val <= groups(i)) = NaN;
                h1 = histogram(thisSlope, 'FaceAlpha', 1.0);
                h1.FaceColor = cmap(i, :);
                set(gca, 'yscale', 'log');
                hold on;
                h1.BinWidth = 1.;
            end
            title(thisTitle);
            xlabel(thisXLabel);
            ylabel(thisYLabel);
        end
        
        function fig = histogram(obj, val, thisTitle, thisXLabel, thisYLabel)
            % Parameters
            % ----------
            % val: vect(float). Value to display.
            % thisTitle: char. Title of the figure.
            % thisXLabel: char. X-axis title.
            % thisYLabel: char. Y-axis title.
            %
            % Return
            % ------
            % fig: Figure object. Displays value on a histogram.
            
            edges = [-25:0.5:25];
            % Colormap
            colors = obj.dzColors;
            cmap1 = DisplayTools.createcolormap( ...
                (numel(edges) - 1) /2, ...
                colors.negative.low, colors.negative.high);
            % red light to dark colors.
            cmap2 = DisplayTools.createcolormap( ...
                (numel(edges) - 1) /2, ...
                colors.positive.low, colors.positive.high);              
            cmap = cat(1, cmap1, [0 0 0], cmap2);
            
            % Histogram
            fig = obj.createFigure();
            
            for i=1:(numel(edges)-1)
                edge = [edges(i) (edges(i+1) - 0.00001)];
                h = histogram(val, edge, 'EdgeColor', 'k', ...
                    'LineStyle','none', 'FaceAlpha', 1.0);
                h.FaceColor = cmap(i, :);
                hold on;
            end
            set(gca, 'yscale', 'log');  
            title(thisTitle);
            xlabel(thisXLabel);
            ylabel(thisYLabel);
            %ylim([0, 10e4]); %?
        end 
        
        function fig = volumeVsArea(obj, bernardData)
            % Parameters
            % ----------
            % bernardData: struct. Observed data from from Bernard et al. 2021.
            %   Fields:
            %   - areas: vect(float). Landslide areas in m^2.
            %   - volumes: vect(float). Landslide volumes in m^3.
            %
            % Return
            % ------
            % fig: Figure object. Displays source volumes as a function
            % of source area. Also displays a log-binned average of the function
            % and regression fit,
            % Bernard et al. 2021 inventory and regression fit,
            % and Massey et al. 2020 scaling.
            
            areaLimits = [10 10^5];
            
            % Bernard et al. 2021 inventory and regression fit.
            fig = obj.createFigure();
            scatter(bernardData.areas, bernardData.volumes, 5, 'filled', ...
                'MarkerFaceColor', [0.8 0.8 0.8]); 
            hold on;
            
            % Slipos source volumes = f(source areas).
            landslide = obj.landslide;
            sources = landslide.sources;
            areas = cellfun(@numel, sources.cellsByLandslide) * landslide.grid.cellArea;
            volumes = cellfun(@(x) x * 25, landslide.sources.dzByLandslide, 'un', 0);
            volumes = cellfun(@(x) sum(x(:)), volumes);
            
            scatter(areas, volumes, 5, 'filled', 'MarkerFaceColor', [0 0 255] / 255);
            title('');
            xlabel('Source volume (m^3)');
            ylabel('Source area (m^2)');            
            set(gca, 'xscale', 'log');
            set(gca, 'yscale', 'log');
            xlim(areaLimits);
            
            % log-binned average volume (positioned on mid-bin area value).
            % assuming areas ~= 0.
            bins = logspace(min(log10(areas)), max(log10(areas)), 16);
            [~, ~, loc] = histcounts(areas, bins);
            loc(loc ==0) = 1;
            binVolume = accumarray(loc(:), volumes(:)) ./ accumarray(loc(:), 1);
            binArea = 0.5 * (bins(1:end-1) + bins(2:end));
            scatter(binArea, binVolume, 'filled', 'r');
            
            % Massey et al. 2020 scaling law.
            Vmasseyall = 10 .^ -0.05 * areaLimits .^ 1.109;
            plot(areaLimits, Vmasseyall, 'm');
            
            % Bernard et al. 2021 fit.
            bernardVolumeFit = 10.^-0.41 * areaLimits .^ 1.2;
            plot(areaLimits, bernardVolumeFit, 'k');
            hold off;
        end
        
        function fig = pdfVsVolume(obj, bernardData)
            % Parameters
            % ----------
            % bernardData: struct. Observed data from from Bernard et al. 2021.
            %   Fields:
            %   - areas: vect(float). Landslide areas in m^2.
            %   - volumes: vect(float). Landslide volumes in m^3.
            %
            % Return
            % ------
            % fig: Figure object. Displays probability density as a function
            % of landslide source volume. Also displays 
            % Bernard et al. 2021 inventory.
            volumeLimits = [0.001 10^6];
            
            % Slipos source volumes
            landslide = obj.landslide;
            sources = landslide.sources;
            volumes = cellfun(@(x) x * 25, landslide.sources.dzByLandslide, 'un', 0);
            volumes = cellfun(@(x) sum(x(:)), volumes);
            
            % log-binned average volume (positioned on mid-bin area value).
            % assuming volume ~= 0.
            fig = obj.createFigure();
            volumeBins = logspace(min(log10(volumes)), max(log10(volumes)), 50);
            volumeBinX = (volumeBins(2:end) - volumeBins(1:end - 1)) ./ 2.;
            volumeFrequency = histcounts(volumes, volumeBins) / numel(volumes);
            scatter(volumeBinX, volumeFrequency, 10, 'r', 'filled');
            hold on;
            bernardVolumeFrequency = histcounts(bernardData.volumes, volumeBins) / ...
                numel(bernardData.volumes);
            scatter(volumeBinX, bernardVolumeFrequency, 10, 'k', 'filled');
            
            legend('Slipos', 'Bernard et al. 2021');
            
            % NB: no idea if possible to calculate a trend. TODO!!!!!!
            
            title('');
            xlabel('Source volume (m^3)');
            ylabel('Probability density (m^{-3})');            
            set(gca, 'xscale', 'log');
            set(gca, 'yscale', 'log');
            xlim(volumeLimits);
        end
    end
end
