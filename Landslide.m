%-----------------------------------------------------------------------------
% Class Landslide simulates the trigger, erosion and deposition of landslides.
% This class allows to track each landslide without amalgamation, thanks to its
% array properties sources and deposits.
% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11
%-----------------------------------------------------------------------------
classdef Landslide < handle
    properties
        grid        % Associated Grid object.
        rock        % Associated Rock object.
        maxInitSlope    % vect(float).
                        % maximum culmann slope from adjacents for each cell.
        unstableCells   % struct listing types of unstable cells.
                        %   Fields:
                        % - all: vect(int). List of indices of unstable cells
                        %   determined by Culmann criterion.
                        % - woLandslide: vect(int). List of indices of unstable 
                        %   cells without landslide (Vr = 0).
                        % - init: vect(int). List of unstable cells
                        %   which were at landslide base and effectively initiated
                        %   the landslides (with Culmann criterion, some unstable 
                        %   cells can be included in the middle of a landslide).                                    
        erosionThickness % vect(float).
                         % Thickness of rock eroded by landslides for each cell.
        depositionThickness  % vect(float).
                             % cells with landslide deposits.
        sources     % struct listing properties of source zones for each
                    %   landslide.
                    %   Fields:
                    %   - cellsByLandslide: matlab cell-array of array(int)
                    %       indexes of cells source of each landslide (cell-array ids).
                    %   - dzByLandslide: matlab cell array of array(positive float).
                    %       Absolute value of thickness of eroded rock for
                    %       each cell source of the landslide (cell-array ids).
                    %   - dzForAllCells: vector(positive float). 
                    %       Absolute value of elevation difference caused by all
                    %       landslide erosion for all cells of the grid.
                    %   - labelForAmalgamatedLandslides: vector(int). Unique
                    %       amalgamated landslide label for each cell, identifying cells
                    %       that constitutes an individual landslide source after
                    %       amalgamation using bwlabel.
        deposits    % struct listing properties of deposition zones for each
                    %   landslide.  
                    %   Fields:
                    %   - cellsByLandslide: matlab cell-array of array(int)
                    %       indexes of cells with deposits for each
                    %       landslide (cell-array ids).
                    %   - dzByLandslide: matlab cell array of array(positive float).
                    %       Thickness of deposit sediment
                    %       for each cell with deposits of the landslide
                    %       (cell-array ids).
                    %   - dzForAllCells: vector(positive float). Absolute value of
                    %       elevation difference caused by all
                    %       landslide deposition for all cells of the grid.
        calibrator  % Calibrator object. For calibration purpose only.
    end
    
    methods
        function obj = Landslide(grid, rock)
            % Configure the object that simulates the landslide distribution.
            %
            % Parameters
            % ----------
            % rock: Rock object. Associated Rock object.
            %
            % Return
            % ------
            % Landslide object 
            obj.grid = grid;
            obj.rock = rock;
            obj.sources.dzByLandslide = {};
            obj.sources.cellsByLandslide = {};
            obj.deposits.dzByLandslide = {};
            obj.deposits.cellsByLandslide = {};
        end
        
        function assignLandslideLabelByAmalgamatingSourcesOrDeposits(obj)
            % Amalgamates landslide sources by their connectivity. This affects a unique
            % amalgamated landslide label to each cell.

            % Reformat dz into a 2D Matrix
            dzIn2D = reshape(obj.sources.dzForAllCells, ...
                [obj.grid.rowCount, obj.grid.colCount]); 
            
            % Label Connected Components
            % L is a matrix where each landslide 'island' has a unique ID
            [L, numLandslides] = bwlabel(~isnan(dzIn2D) & dzIn2D > 0, 8);           
            obj.sources.labelForAmalgamatedLandslides = L(:);
            

            dzIn2D = reshape(obj.deposits.dzForAllCells, ...
                [obj.grid.rowCount, obj.grid.colCount]); 
            [L, numLandslides] = bwlabel(~isnan(dzIn2D) & dzIn2D > 0, 8);
            obj.deposits.labelForAmalgamatedLandslides = L(:);
            
        end
        
        function calcUnstableCells(obj)
            % Calculate which cells are unstable according Culmann's criterion
            % applied on the local slope (the cell with its neighbours)
                        
            [dzWithAdjacents slopesWithAdjacents] = ...
                obj.grid.getUpstreamDzAndSlopesWithAdjacents();
            rock = obj.rock;
            
            % Compute the "local Culmann" height for each cell of the grid
            % Keep only the unstable points 1) with positive height and
                % 2) with slope above a constant (was initially above phi)
            % MOD Seb 2023-01-12 MOD replace loop by matrix handling
            H = max(dzWithAdjacents, 0);
            Hc = rock.getCulmannHeight(slopesWithAdjacents);
            Hr = H ./ Hc;
            Hr(find(slopesWithAdjacents < ...
                rock.phi * rock.minAngleFactorForUnstableCell)) = 0;
            maxHRatio = max(Hr, [], 2)';
            obj.maxInitSlope = max(slopesWithAdjacents, [], 2)';
                       
            % Determine unstable cells
            unstableCells = find(maxHRatio > 1);
            % sort unstable cells by their ascending elevation MOD Seb 2023-01-12
            [~, ind] = sort(obj.grid.z(unstableCells));
            obj.unstableCells.all = unstableCells(ind);
        end
        
        function calcErosion(obj)
            % Determine which cell is eroded by landslides and calculate the
            % amount of erosion for each cell , using an adapted version of 
            % Culmann criterion failure.
            %
            % NB: Since algorithm to detect unstable cells differs from algorithm
            % to fail the plane, there are some landslides which consists of only 
            % 1 unstable cells. These landslides are not put in the sources and deposits
            % and the cells are put into unstableCellsWoLandslide.
            grid = obj.grid;
            z = repmat(grid.z, 1);
            
            unstableCells = obj.unstableCells.all;
            obj.unstableCells.woLandslide = [];
            obj.unstableCells.init = [];
            
            landslideIdx = 0;
            % Handle each landslides. Note that there is less landslides than unstables
            % cells, since a landslide failure plane can include an unstable cell.
            
            while isempty(unstableCells) == 0
                landslideIdx = landslideIdx + 1;
                zold = repmat(z, 1);
                % Determine the failure initiation
                initCell = unstableCells(1);
                
                % Determine the tan of the failure angle               
                failureAngleTan = tand((obj.maxInitSlope(initCell) + obj.rock.phi) / 2);
                
                % List of cells belonging to this landslide
                thisLandslideCells = initCell;
                % List of cells on the landslide front (that is iteratively updated)
                frontCells = initCell;
                
                % While the landslide front has some new cells
                while isempty(frontCells) == 0    
                    adjacents = grid.adjacentCells(frontCells, :);
                    adjacents(adjacents == 0) = initCell;
                    %distance = grid.distanceFromAdjacents(frontCells, :);
                    distance = grid.getDistanceBetweenCells(adjacents, initCell);
                    % Determine unstable cells among the adjacent cells and add them
                    % to the list of cells to erode for this landslide
                    H = (z(adjacents) - z(initCell));
                    Hc = distance .* failureAngleTan; 
                    if numel(frontCells) == 1
                        cellsToAddToThisLandslide = adjacents(H > Hc);
                    else
                        cellsToAddToThisLandslide = adjacents(H > Hc)';
                    end
                    [cellsToAddToThisLandslide, ~] = ...
                        setdiff(cellsToAddToThisLandslide, thisLandslideCells);      
                    thisLandslideCells = [thisLandslideCells cellsToAddToThisLandslide];
                    % Update of the landslide front cells
                    frontCells = repmat(cellsToAddToThisLandslide, 1);
                end
                if numel(thisLandslideCells) == 1 && ...
                    (zold(thisLandslideCells) - z(thisLandslideCells)) == 0
                    obj.unstableCells.woLandslide = ...
                        [obj.unstableCells.woLandslide thisLandslideCells];
                    landslideIdx = landslideIdx - 1;
                else
                    % Remove the initCell, which won't be eroded
                    thisLandslideCells(thisLandslideCells == initCell) = [];
                    % Erode the cells of the landslide list
                    distance = grid.getDistanceBetweenCells(thisLandslideCells, initCell); 
                    Hc = distance .* failureAngleTan;
                    z(thisLandslideCells) = (Hc + z(initCell));
                    obj.sources.dzByLandslide{landslideIdx} = ...
                        (zold(thisLandslideCells) - z(thisLandslideCells));
                    obj.sources.cellsByLandslide{landslideIdx} = thisLandslideCells;
                    
                    % Add the init cell to the list of initiating cells.
                    obj.unstableCells.init = ...
                        [obj.unstableCells.init initCell];
                end
                % Remove from the unstable cell list the already failed cells
                unstableCells = setdiff(unstableCells, thisLandslideCells);
                unstableCells = setdiff(unstableCells, initCell);
            end

            obj.sources.dzForAllCells = grid.z - z;
        end
        
        function arrayOfLabeledLandslides = getArrayOfLabeledLandslides(obj)
            % Get a 2-D matrix that link each cell that is source of a landslide to the
            %   label corresponding to the modeled landslide.
            % Return
            % ------
            % arrayOfLabeledLandslides: 2-D int. Values identify cells of each
            %   landslide on the raster grid. 0: no landslide. NaN: outside DEM.

            A = landslide.sources.cellsByLandslide;
            % number of pixels in each landslide
            counts = cellfun(@length, A);

            % vector of labels (e.g., [1, 1, 2, 2, 2])
            labels = repelem(1:numel(A), counts);
            % Flatten the cell array into one long vector of indices
            allIndices = [A{:}];

            % 4. Initialize the matrix and assign labels
            arrayOfLabeledLandslides = zeros(obj.grid.rowCount, obj.grid.colCount);
            arrayOfLabeledLandslides(allIndices) = labels;
        
        end
        
        function setErosionFromDzVector(obj, dz)
            % Determine which cell is eroded by landslides and calculate the
            % amount of erosion for each cell, based on the dz supplied.
            %
            % Parameters
            % ----------
            % dz: vect(float). Difference of elevation for each cell of the
            % grid (positive: deposition, negative: erosion).
            obj.sources.cellsByLandslide{1} = find(dz < 0);
            obj.sources.dzByLandslide{1} = -dz(obj.sources.cellsByLandslide{1});
            obj.sources.dzForAllCells = max(-dz, 0);
            obj.unstableCells.all = [];
            obj.unstableCells.woLandslide = [];
            obj.unstableCells.init = [];
            
        end
        
        function calcDeposition(obj)
            % Determine which cell receive deposition and calculate the amount
            % of landslide deposits for each cell, using the rockiton method.
            %
            % NB1: in some cases, the succession of deposits can make a cell a
            % depression. Slipos doesn't explicitly manage this case and the deposit
            % is done by taking into account a slope of 0.
            %
            % NB2: the former version of Slipos introduced some randomness in
            % the direction of the rockiton but still consider the slope on the
            % steepest descent. Here, we select the steepest descent for the slope
            % and the direction of the rockiton to next cell.
            %
            % ----------------NB3: the former version of Slipos handled landslide by landslide, 
            % and then rockiton by rockiton (from the lowest to the highest). 
            % The alternative solution we implement here is to make rockitons 
            % agregating all landslides, and handle each aggregated rockiton from 
            % the lowest to the highest.------------------ TO DELETE?

            %{
            % take all source cells and sort them by their ascending elevation
            z = repmat(obj.afterErosionZ, 1);
            sourceCells = unique(cell2mat(obj.sources.cells));
            [~, ind] = sort(z(sourceCells));
            sourceCells = sourceCells(ind);   
            
            % Loop on each rockiton i
            for i = 1:numel(sourceCells)
                % Initial position of the rockiton
                cell = sourceCells(i);
                Vr = (grid.z - obj.afterErosionZ) * cellArea; % Initial rockiton thickness
                % Handle rockiton until depletion
                while Vr > 0
                    % indicates if the rockiton reaches a perimeter baseline
                    % cell, in this case the rockiton stops
                    if ismember(cell, grid.perimeter)
                        break;
                    end
                    % get slope and other info from adjacents, given the z
                    % updated from previous moves of rockitons (important)
                    rockitonDz = Vr / cellArea;
                    adjacents = grid.adjacentCells(cell, :);
                    [dz slope] = ...
                        grid.getDownstreamDzAndSlopesWithAdjacentsFromCell(cell, z);
                    % slope is positive for the downstream cells
                    % /positive for the upstream cells
                    
                    maxSlopeIdx = find(slope == max(slope));
                    steepestAdjacentCell = adjacents(maxSlopeIdx);
                    
                    depositionDz = rock.getDepositThickness( ...
                        grid.distanceFromAdjacents( ...
                            cell, maxSlopeIdx), ...
                        dz(maxSlopeIdx), slope(maxSlopeIdx), rockitonDz); 
                    
                    % Update topography and rockiton volume
                    if depositionDz ~= 0
                        z(cell) = z(cell) + depositionDz; 
                        Vr = Vr - depositionDz * cellArea;                        
                        depositCells = [depositCells cell];
                            % add cell to the deposit cell list of the landslide
                    end
                    cell = steepestAdjacentCell; % rockiton moves to this cell
                end
                % Update the deposit properties of the landslide landslideIdx
                depositCells = unique(depositCells);
                obj.deposits.cells{landslideIdx} = depositCells;
                obj.deposits.thickness{landslideIdx} = ...
                    z(depositCells) - beforeLandslideZ(depositCells);
            end
            obj.afterDepositionZ = z;
            end
            %}
            
            sources = obj.sources;
            grid = obj.grid;
            cellArea = grid.cellArea;
            rock = obj.rock;
            z = grid.z - obj.sources.dzForAllCells;
            
            % Loop on each landslide landslideIdx
            for landslideIdx = 1:size(sources.cellsByLandslide, 2)
                zold = z;
                % sort landslide cells by their ascending elevation
                [~, ind] = sort(z(sources.cellsByLandslide{landslideIdx}));
                sourceCells = sources.cellsByLandslide{landslideIdx}(ind);
                sourceThickness = sources.dzByLandslide{landslideIdx}(ind);
                depositCells = [];
                % Loop on each rockiton i
                for i = 1:numel(sourceCells)
                
                    % Initial position of the rockiton
                    cell = sourceCells(i);
                    Vr = sourceThickness(i) * cellArea; % Initial rockiton volume
                    
                    % Handle rockiton until depletion
                    while Vr > 0
                        % indicates if the rockiton reaches a perimeter 
                        % cell, in this case the rockiton stops
                        if ismember(cell, grid.perimeter) || isnan(z(cell))
                            break;
                        end
                    
                        % get slope and other info from adjacents, given the z
                        % updated from previous moves of rockitons (important)
                        adjacents = grid.adjacentCells(cell, :);
                        [dz slope] = ...
                            grid.getDownstreamDzAndSlopesWithAdjacentsFromCell(cell, z);
                        % slope is positive for the downstream cells
                        % /positive for the upstream cells
                        
                        maxSlopeIdx = find(slope == max(slope), 1);
                        steepestAdjacentCell = adjacents(maxSlopeIdx);

                        rockitonDz = Vr / cellArea;
                        depositionDz = rock.getDepositThickness( ...
                            grid.distanceFromAdjacents( ...
                                cell, maxSlopeIdx), ...
                            dz(maxSlopeIdx), slope(maxSlopeIdx), rockitonDz); 
                        
                        % Update topography and rockiton volume
                        if depositionDz ~= 0
                            z(cell) = z(cell) + depositionDz; 
                            Vr = Vr - depositionDz * cellArea;
                            
                            depositCells = ...
                                [depositCells cell];
                                % add cell to the deposit cell list of the landslide
                        end
                        cell = steepestAdjacentCell; % rockiton moves to this cell
                    end
                end
                
                % Update the deposit properties of the landslide landslideIdx
                depositCells = unique(depositCells);
                obj.deposits.cellsByLandslide{landslideIdx} = depositCells;
                obj.deposits.dzByLandslide{landslideIdx} = ...
                    z(depositCells) - zold(depositCells);
            end
            obj.deposits.dzForAllCells = z - grid.z + obj.sources.dzForAllCells;
        end
        
        function run(obj)
            % Run Slipos.
            
            % For calibration purpose only (on deposits)
            if ~isempty(obj.calibrator) && obj.calibrator.depositOnly == 1                                
                obj.setErosionFromDzVector(obj.calibrator.observedDz);
            % Full Slipos behavior
            else
                obj.calcUnstableCells();
                obj.calcErosion();
            end
            obj.calcDeposition();
            
            obj.assignLandslideLabelByAmalgamatingSourcesOrDeposits();
        end
        
        function setCalibrator(obj, calibrator)
            % For calibration purpose only
            %
            % Parameters
            % ----------
            % calibrator: Calibrator object
            obj.calibrator = calibrator;
            obj.calibrator.currentLandslide = obj;
        end
    end
end