classdef Decomposition
    %DECOMPOSITION Thickness-weighted decomposition on a t-n-sigma grid.
    %   D = postprocessing.Decomposition(GRID, WATERDEPTH) creates an
    %   analysis object. GRID is produced by Analysis.makeGrid and
    %   WATERDEPTH is nt-by-nn (or nt-by-nn-by-nsig). Use decompose(F) to
    %   split F into its eight mutually orthogonal components.

    properties(SetAccess=immutable)
        Grid struct
        WaterDepth double
    end

    methods
        function obj = Decomposition(grid, waterDepth)
            arguments
                grid struct
                waterDepth double {mustBeNonnegative}
            end
            requiredFields = {'t', 'n', 'sig', 'T'};
            assert(all(isfield(grid, requiredFields)), ...
                'ADCPtools:PostProcessing:InvalidGrid', ...
                'grid must be created with postprocessing.Analysis.makeGrid.')
            obj.Grid = grid;
            obj.WaterDepth = obj.expand(waterDepth);
        end

        function [components, averages] = decompose(obj, field)
            %DECOMPOSE Return orthogonal and cumulative average components.
            %   Both outputs are 1-by-8 cell arrays. Components are ordered
            %   as mean, time, lateral, vertical, lateral-vertical,
            %   time-vertical, time-lateral, and full interaction.
            field = obj.expand(field);
            averages = cell(1, 8);
            averages{8} = field;
            averages{7} = obj.depthAverage(field);
            averages{6} = obj.lateralAverage(field);
            averages{5} = obj.timeAverage(field);
            averages{4} = obj.lateralAverage(averages{5});
            averages{3} = obj.depthAverage(averages{5});
            averages{2} = obj.lateralAverage(averages{7});
            averages{1} = obj.lateralAverage(averages{3});

            components = cell(1, 8);
            components{1} = averages{1};
            components{2} = averages{2} - components{1};
            components{3} = averages{3} - components{1};
            components{4} = averages{4} - components{1};
            components{5} = averages{5} - components{1} - components{3} - components{4};
            components{6} = averages{6} - components{1} - components{2} - components{4};
            components{7} = averages{7} - components{1} - components{2} - components{3};
            components{8} = averages{8} - components{1} - components{2} - components{3} - ...
                components{4} - components{5} - components{6} - components{7};
        end

        function value = mean(obj, field)
            %MEAN Return the thickness-weighted mean of a field.
            value = obj.lateralAverage(obj.depthAverage(obj.timeAverage(field)));
            value = value(1);
        end
    end

    methods(Access=private)
        function value = timeAverage(obj, value)
            value = obj.expand(value);
            numerator = trapz(obj.Grid.t, obj.WaterDepth .* value, 1);
            denominator = trapz(obj.Grid.t, obj.WaterDepth, 1);
            value = obj.expand(numerator ./ denominator);
        end

        function value = lateralAverage(obj, value)
            value = obj.expand(value);
            numerator = trapz(obj.Grid.n, obj.WaterDepth .* value, 2);
            denominator = trapz(obj.Grid.n, obj.WaterDepth, 2);
            value = obj.expand(numerator ./ denominator);
        end

        function value = depthAverage(obj, value)
            value = obj.expand(value);
            numerator = trapz(obj.Grid.sig, value, 3);
            denominator = obj.Grid.sig(end) - obj.Grid.sig(1);
            value = obj.expand(numerator ./ denominator);
        end

        function value = expand(obj, value)
            targetSize = size(obj.Grid.T);
            inputSize = size(value);
            inputSize(end+1:3) = 1;
            assert(all(inputSize == 1 | inputSize == targetSize), ...
                'ADCPtools:PostProcessing:InvalidFieldSize', ...
                'Field dimensions must be singleton or match the evaluation grid.')
            value = repmat(reshape(value, inputSize), targetSize ./ inputSize);
        end
    end
end
