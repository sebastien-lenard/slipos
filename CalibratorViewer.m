%-----------------------------------------------------------------------------
% Class CalibratorViewer displays figures related to the output of a 
% Calibrator object (calibration results).
% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11.
%-----------------------------------------------------------------------------
classdef CalibratorViewer < handle
    properties
        currentFigId    % int. Id of the current figure to be displayed.
        dataTable       % table(float). Data table of the calibration.
        filename        % char. Filename of the record of calibration data.
        % Range of calibrated parameters:
        % Stability and erosion:
        cohesion        % vect(float). cohesion in kPa.
        cohesionDelta   % vect(float). cohesion decrease due to the event (compared to
                        %   pre-event cohesion. in kPa.
        phi             % vect(float). Angle of internal friction in degrees.
        % Deposition:
        K               % vect(float). Minimal deposit thickness on a cell by a 
                        % rockiton in m.
        Sc              % vect(float). Angle of repose, also called critical slope,
                        % in degrees.
        depositOnly     % depositOnly: int. If 1, will parameter landslide source with
                        %   observed dz data and only run the deposit part of Slipos. 
                        %   In that case,
                        %   cohesionRange and phiRange are not used by the calibrator.
    end
    properties(Constant)
        labels = struct( ...
            'cohesion', 'C in kPa', ...
            'cohesionDelta', '\DeltaC in kPa', ...
            'phi', 'Phi in °', ...
            'K', 'K in m', ...
            'Sc', 'Sc in °');
    end
    methods
        function obj = CalibratorViewer(filename, cohesionInit, depositRMSECapMax, ...
            RMSECapMax);
            % Configure the object that displays the properties of the calibrator
            % object.
            %
            % Parameters
            % ----------
            % filename: char. Filename of the record of calibration data.
            % name: char. Name of the calibration: deposits only, sources
            %   and deposits.
            % cohesionInit: double. Amount of initial (pre-earthquake) cohesion, from
            %   which cohesionDelta is calculated.
            % depositRMSECapMax: double. Maximum value of deposit RMSE displayed,
            %   above which the values are capped. Used for full-Slipos which tends
            %   to have a large absolute range of RMSE while we focus on the smallest
            %   ones.
            %   NB: We could also do this for full RMSE...
            % RMSECapMax: double. Maximum value of RMSE displayed,
            %   above which the values are capped. Used for full-Slipos which tends
            %   to have a large absolute range of RMSE while we focus on the smallest
            %   ones.
            obj.currentFigId = length(findobj('type', 'figure'));
            obj.filename = filename;
            obj.dataTable = readtable(filename);
            obj.cohesion = unique(obj.dataTable.('cohesion'));
            if cohesionInit < max(obj.cohesion)
                warning(['cohesionInit < max cohesion in file, we restrict the ', ...
                    'data to display to cohesion below cohesionInit %d'], ...
                    cohesionInit);
                obj.dataTable = obj.dataTable( ...
                    obj.dataTable.cohesion <= cohesionInit, :);
                obj.cohesion = unique(obj.dataTable.('cohesion'));
            end
            obj.dataTable.depositRMSECapped = obj.dataTable.depositRMSE;
            if depositRMSECapMax < max(obj.dataTable.depositRMSE)
                warning(['deposit RMSE higher than depositRMSECapMax, we cap all ', ...
                    'above to depositRMSECapMax only for display of%d'], ...
                    depositRMSECapMax);
                obj.dataTable.depositRMSECapped( ...
                    obj.dataTable.depositRMSE > depositRMSECapMax) = depositRMSECapMax;
            end
            obj.dataTable.RMSECapped = obj.dataTable.RMSE;
            if RMSECapMax < max(obj.dataTable.RMSE)
                warning(['RMSE higher than RMSECapMax, we cap all ', ...
                    'above to RMSECapMax only for display of%d'], ...
                    RMSECapMax);
                obj.dataTable.RMSECapped( ...
                    obj.dataTable.RMSE > RMSECapMax) = RMSECapMax;
            end
            obj.dataTable.cohesionDelta = cohesionInit - obj.dataTable.cohesion;
            obj.cohesion = unique(obj.dataTable.('cohesion'));
            obj.cohesionDelta = unique(obj.dataTable.('cohesionDelta'));
            obj.dataTable.cohesionDelta = cohesionInit - obj.dataTable.cohesion;
            obj.phi = unique(obj.dataTable.('phi'));
            obj.K = unique(obj.dataTable.('K'));
            obj.Sc = unique(obj.dataTable.('Sc'));
            obj.depositOnly = unique(obj.dataTable.('depositOnly'));
        end
        
        function fig = createFigure(obj)
            % Create new figure object            
            obj.currentFigId = obj.currentFigId + 1;
            fig = figure(obj.currentFigId);
        end
        
        function fig = imageOf3Variables(obj, xName, yName, zName, cmap, thisTitle, ...
            axisProperties)
            % Parameters
            % ----------
            % xName: char. x fieldname.
            % yName: char. y fieldname.
            % cmap: char. Colormap.
            % thisTitle: char. Title of the figure.
            % axisProperties: struct(yMax = double [Max value to display for y], 
            %   yMinorTickValues = vect(double) [Location of minor y ticks},
            %   yTicks = vect(double) [location of major y ticks], yTickLabels =
            %   vect(double) [labels of major y ticks]).
            % Return
            % ------
            % fig: Figure object. Displays z as a function of x and y, on an image
            % chart.
            data = sortrows(obj.dataTable, {xName yName});
            z = ones(length(obj.(yName)), length(obj.(xName)));
            for i = 1:length(obj.(xName))
                start = (i - 1) * length(obj.(yName)) + 1;
                %vect = vect(end:-1:1);
                z(1:length(obj.(yName)), i) = ...
                    data.(zName)(start:(start + length(obj.(yName)) - 1));
            end
            fig = obj.createFigure();
            colormap(cmap);
            %imagesc(obj.(xName), log(obj.(yName)), z);
            surface(obj.(xName), obj.(yName), z, EdgeColor = 'none');
            h = gca;
            h.TickDir = 'out';
            h.YAxis.MinorTick = 'on'; % Must turn on minor ticks if they are off
            h.YAxis.MinorTickValues = axisProperties.yMinorTickValues;
            
            yticks(axisProperties.yTicks);
            yticklabels(axisProperties.yTickLabels);
            thisColorBar = colorbar;
            thisColorBar.TickDirection = 'out';
            thisColorBar.LineWidth = 1;
            thisColorBar.TickLength = 0.025;
            title(thisTitle);
            xlabel(obj.labels.(xName));
            ylabel(obj.labels.(yName));
            xlim([min(obj.(xName)), max(obj.(xName))]);
            ylim([min(obj.(yName)), axisProperties.yMax]);
            set(gca, 'TickDir', 'out');
            set(gca, 'fontsize', 14);
            set(gca, 'box', 'off');
            set(gca, 'LineWidth', 1, 'TickLength', [0.025, 0.025]);
            %set(gca, 'YDir', 'normal'); % 'YScale', 'log', 
            %set(gca, 'YScale', 'log');
            set(gca, 'XMinorTick', 'on');
        end
    
    end
end
