%-----------------------------------------------------------------------------
% Class RasterGrid stores the properties of a raster DEM and allow calculations
% on adjacent cells.
% NB: requires topotoolbox to work class GRIDObj and functions ind2coord
% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11
%-----------------------------------------------------------------------------
classdef RasterGrid < handle
    properties
        demFilename % char. Name of the filename containing the DEM data.
        gridObj     % Topotoolbox GRIDobj object
        x           % vect(float). X-coordinate of the cells.
        y           % vect(float). Y-coordinate of the cells.        
        z           % vect(float). Initial elevations in m.        
        dx          % float. Resolution of the grid in m.
        rowCount    % float. Number of rows.
        colCount    % float. Number of columns.
        cellArea    % float. Cell area in m^2. (dx.^2 for rasters)
        adjacentCells % array(int, dim:2). List for each cell (dim 1), its
                    %   adjacents (dim 2).
        distanceFromAdjacents
                    % array(float, dim:2). List for each cell (dim 1), the distance
                    %   with its adjacent cells (dim 2).
        perimeter   % vect(int). Cells belonging to the perimeter.
    end
    
    methods
        function obj = RasterGrid(demFilename)
            % Configure the grid object.
            %
            % Parameters
            % ----------
            % demFilename: char. Name of the filename containing the DEM data.
            %
            % Return
            % ------
            % RasterGrid object
            
            obj.demFilename = demFilename;
            obj.gridObj = GRIDobj(demFilename);
            [x, y] = ind2coord(obj.gridObj, 1:numel(obj.gridObj.Z));
                % returns x = [1 1 1 ... n n n] and y = [m m-1 m-2 ... 3 2 1]
            obj.x = x';
            obj.y = y';
            obj.z = (reshape(obj.gridObj.Z, 1, [numel(obj.gridObj.Z)]));
                % keep the same order of values as x and y: 
                    % z(1) corresponds to cell x = 1 y = m
                    % z(2) corresponds to cell x = 1 y = m-1
            obj.rowCount = obj.gridObj.size(1);
            obj.colCount = obj.gridObj.size(2);
            obj.dx = obj.gridObj.cellsize;
            obj.cellArea = obj.dx .^ 2;
            obj.perimeter = unique([1:obj.rowCount ... %left
                (obj.rowCount * (obj.colCount - 1) + [1:obj.rowCount]) ... % right
                1 + obj.rowCount .* [0:(obj.colCount - 1)] ... %top
                obj.rowCount .* [1:obj.colCount]]); % bottom
            obj.calcAdjacentCells();
            obj.calcDistanceFromAdjacents();        
        end
        
        function calcAdjacentCells(obj)
            % Calculate the list of adjacent cell ids for each cell c of the object.
            % Adjacents are ordered in directions 1 to 8 so that:
            % 8 1 2
            % 7 c 3
            % 6 5 4
            cellCount = numel(obj.z);
            adjacents = zeros(cellCount, 8);
            rowCount = obj.rowCount;
            colCount = obj.colCount;            

            adjacents(:, 1) = (1:cellCount)' + rowCount;
            adjacents(:, 2) = (1:cellCount)' + rowCount + 1;
            adjacents(:, 3) = (1:cellCount)' + 1;
            adjacents(:, 4) = (1:cellCount)' - rowCount + 1;
            adjacents(:, 5) = (1:cellCount)' - rowCount;
            adjacents(:, 6) = (1:cellCount)' - rowCount - 1;
            adjacents(:, 7) = (1:cellCount)' - 1;
            adjacents(:, 8) = (1:cellCount)' + rowCount - 1;
            
            % Remove some adjacents for borders
            adjacents(adjacents <= 0) = 0;
            adjacents(adjacents > cellCount) = 0;
            adjacents(1:rowCount:(rowCount * (colCount - 1)), [4 5 8]) = 0;
            adjacents(rowCount:rowCount:(rowCount * colCount), [2 6 7]) = 0;
            
            obj.adjacentCells = int64(adjacents);
        end
        
        function calcDistanceFromAdjacents(obj)
            % calculate for each adjacent the distance from the cell.
            cellCount = numel(obj.z);
            distance(1:cellCount, 1) = obj.dx;
            distance(:, 3) = obj.dx;
            distance(:, 5) = obj.dx;
            distance(:, 7) = obj.dx;
            distance(:, 2) = sqrt(2) * obj.dx;
            distance(:, 4) = sqrt(2) * obj.dx;
            distance(:, 6) = sqrt(2) * obj.dx;
            distance(:, 8) = sqrt(2) * obj.dx;
            distance(obj.adjacentCells == 0) = 1e-9; % to avoid division by null in other methods
            obj.distanceFromAdjacents = distance;
            
        end
        
        function slope = getSlope(obj)
            % Return
            % slope: vect(float). Slope in degrees for each grid cell.
            gradient = gradient8(obj.gridObj);
            slope = reshape(atand(gradient.Z), 1, [numel(obj.gridObj.Z)]);
        end
        
        function [dzWithAdjacents slopesWithAdjacents] = ...
            getUpstreamDzAndSlopesWithAdjacents(obj)
            % Return
            % ------
            % dzWithAdjacents: array(float, dim:2). Difference of elevation
            %   for each cell (dim: 1) with its adjacents (dim: 2). Dz is positive 
            %   for an adjacent cell higher than the cell.
            % slopesWithAdjacents: array(float, dim:2). Slope in degrees
            %   for each cell (dim: 1) with its adjacents (dim: 2). Slope is positive
            %   for an adjacent cell higher than the cell.
            
            adjacents = obj.adjacentCells;
            adjacentsZ = NaN(numel(obj.z), 8);
            adjacentsZ(adjacents ~= 0) = obj.z(adjacents(adjacents ~= 0));
            dzWithAdjacents = adjacentsZ - obj.z(:);
            %{
            Code above replace this unperformant loop
            for cell = 1:numel(obj.x)
                adjacents = obj.adjacentCells(cell, :);
                adjacents(adjacents == 0) = cell;
                dzWithAdjacents(cell, :) = (obj.z(adjacents) - obj.z(cell))';
            end
            %}
            slopesWithAdjacents = atand(dzWithAdjacents ./ obj.distanceFromAdjacents);
        end
        
        function [dz slope] = getDownstreamDzAndSlopesWithAdjacentsFromCell(obj, cell, z)
            % Parameters
            % ----------
            % cell: int.
            %   index of the cell for which the adjacent infos are required.
            % z: vect(float).
            %   Elevation on which make the calculation.
            %
            % Return
            % ------
            % dz: vect(float).
            %   Difference of elevation between neighbors and cell in m. Dz is positive
            %   for an adjacent cell lower than the cell.
            % slope: vect(float).
            %   Slope between neighbors and cell in degrees. Slope is positive 
            %   for an adjacent cell lower than the cell.
            
            distance = obj.distanceFromAdjacents(cell, :);
            adjacents = obj.adjacentCells(cell, :);
            adjacents(adjacents == 0) = cell;
            dz = (z(cell) - z(adjacents));         
            slope = atand(dz ./ distance);
        end
        
        function distance = getDistanceBetweenCells(obj, otherCells, initCell)
            % Parameters
            % ----------
            % otherCells: vect(int). 
            %   List of cell indexes for which we need the distance.
            % initCell: int.
            %   Index of the cell from which distance is calculated.
            %
            % Return
            % ------
            % distance: vect(float).
            %   Distance between the cells and the init cell in m.
            distance = sqrt( ...
                (obj.x(otherCells) - obj.x(initCell)) .^ 2 + ...
                (obj.y(otherCells) - obj.y(initCell)) .^ 2);
        end
    end
end