%---------------------------------------------------------------------------------------
% Class Fault simulates the change of rock properties related to a fault.
%
% NB: class only works for southwest - northeast oriented fault like in the
%   Kaikōura setting.
%
% author: Sebastien Lenard
% date: 2023-12-26
%---------------------------------------------------------------------------------------
classdef Fault < handle
    properties
        distanceToFault; % distance to fault for each point of a grid.
    end
    methods
        function obj = Fault(faultData)
            % Configure the object.
            %
            % Parameters
            % ----------
            % faultData: 2D array(double).
            %   Matrix of the delineation of the fault. Matrix size should be equal to
            %   the size of the DEM of the area, with -500 values at the location of the
            %   fault and NaN elsewhere.
            %
            % Return
            % ------
            % Fault object.
            obj.distanceToFault = faultData;
        end
        function calculateDistanceToFault(obj)
            % Calculate and update distance to fault property to actual values.
            %
            % NB: The following code work because the fault is always going from
            %   southwestward to northeastward, without 180 deg changing direction.
            distanceToFault = obj.distanceToFault;
            cellIds1 = find(distanceToFault == -500);
            cellIds2 = cellIds1;
            distanceToFault(cellIds1) = 0;

            for cellIdx = 1:length(cellIds1)
                cellId = cellIds1(cellIdx);
                if isnan(distanceToFault(cellId - 1)) & ...
                    isnan(distanceToFault(cellId + size(distanceToFault, 1)))
                    cellIds2(end + 1) = cellId + size(distanceToFault, 1);
                    distanceToFault(cellIds2(end)) = 0;
                end
            end
            fprintf('%s: Done initialization of distanceToFault to 0 at fault.\n', ...
                mfilename());
            % Calculation and update distance diagonal from fault
            % NB: There might be a function which does that, or simpler.
            % NB: The following code work because the fault is always going from
            %   southwestward to northeastward, without 180 deg changing direction.
            for cellIdx = 1:length(cellIds2)
                [row col] = ind2sub(size(faultData), cellIds2(cellIdx));
                            cellId = cellIds2(cellIdx);
                % right diagonal.
                distance = 1;
                rowToUpd = row + distance;
                colToUpd = col + distance;
                while rowToUpd <= size(faultData, 1) &  colToUpd <= size(faultData, 2)
                    distanceToFault(rowToUpd, colToUpd) = distance;
                    distance = distance + 1;
                    rowToUpd = row + distance;
                    colToUpd = col + distance;
                end
                % left diagonal.
                distance = 1;
                rowToUpd = row - distance;
                colToUpd = col - distance;
                while rowToUpd > 0 &  colToUpd > 0
                    distanceToFault(rowToUpd, colToUpd) = distance;
                    distance = distance + 1;
                    rowToUpd = row - distance;
                    colToUpd = col - distance;
                end
            end
            obj.distanceToFault = distanceToFault;
            fprintf('%s: Done calculation and update of distanceToFault.\n', ...
                mfilename());
        end
    end
end
