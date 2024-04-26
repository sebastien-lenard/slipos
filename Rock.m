%-----------------------------------------------------------------------------
% Class Rock simulates the behavior of rocks and sediment
% Associated to a grid when the properties are described for each cell.
% author: Sebastien Lenard, Benjamin Bruneau, Dimitri Lague
% date: 2023-01-11
%-----------------------------------------------------------------------------
classdef Rock < handle
    properties
        grid        % RasterGrid.
        % Stability and erosion parameters:
        cohesion    % float or vect(float).
                    % cohesion in Pa. If vector, cohesion values for each grid cell.
        phi         % float. Angle of internal friction in degrees.
        % Deposition parameters:
        K           % float. Minimal deposit thickness on a cell by a rockiton in m.
        Sc          % float. Angle of repose, also called critical slope, in degrees.
    end
    properties(Constant)
        rho = 2600;  % float. Rock density in kg/m3.
        g = 9.81;    % float. gravitational acceleration in m/s^2 (Pa.m^2/kg).
        minAngleFactorForUnstableCell = 1; %1/ 5.7; % float. Arbitrary factor to multiply by 
            % phi, which gives a slope angle in degrees below
            % which a cell cannot be unstable. This angle was previously = Phi, but that
            % artificially make stable some cells which can be not for phi > 7.
            % This parameter probably depends on the setting.
            % Update 2024-01-15: should be 1, physically impossible below 1.
        minRockitonDz = 0.1; % float. Minimal thickness of a rockiton in m,
                             % below which it is fully deposited.
        % maxCountOfLandslides  % int. Maximum amount of landslides.
    end

    methods
        function obj = Rock(grid, cohesion, phi, K, Sc)
            % Configure the object.
            %
            % Parameters
            % ----------
            % cohesion: float or vect(float).
            %   cohesion in Pa. If vector, cohesion values for each grid cell.
            % phi: float. Angle of internal friction in degrees.
            % K: float. Minimal deposit thickness on a cell by a rockiton in m.
            % Sc: float. Angle of repose, also called critical slope, in degrees.
            % grid: RasterGrid.
            %
            % Return
            % ------
            % Rock object

            obj.grid = grid;
            obj.cohesion = cohesion;
            obj.phi = phi;
            obj.K = K;
            obj.Sc = Sc;
        end

        function Hc = getCulmannHeight(obj, slope)
            % Parameters
            % ----------
            % slope: vect(float). Slope in degrees.
            %
            % Return
            % ------
            % Hc: vect(float). Culmann height in m.
            Hc = max(4 .* obj.cohesion ./ (obj.rho .* obj.g) .* (sind(slope) ...
                    .* cosd(obj.phi)) ./ (1 - cosd(slope - obj.phi)), 0);
        end

        function depositionDz = getDepositThickness(obj, distance, dz, slope, ...
            rockitonDz)
            % determine thickness of deposits by a rockiton at a cell of the grid,
            % given the parameters with another cell (an adjacent cell) and the
            % thickness of the rockiton.
            %
            % NB1: Not certain that the former version dealt with local depressions
            %
            % Parameters
            % ----------
            % distance: float. Distance with the other cell in m.
            % dz: float. Difference of elevation with the other cell in m.
            % slope: float. Slope in degrees with the other cell.
            % rockitonDz: float. Thickness in m of the rockiton before deposition.
            %
            % Return
            % ------
            % dz: float. Deposit thickness by the rockiton.
            if rockitonDz < obj.minRockitonDz
                depositionDz = rockitonDz;
            elseif slope > obj.Sc
                depositionDz = min(obj.K, rockitonDz);
            else
                dzc = distance * tand(obj.Sc); % height to keep Sc
                depositionDz = min(max(dzc - dz, obj.K), rockitonDz);
                    % dzc - dz cannot be negative because slope <= obj.Sc
                    % Seb. added K here 2022-12-20
            end
        end
    end
end
