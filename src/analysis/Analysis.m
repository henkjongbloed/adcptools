classdef Analysis
    %ANALYSIS Small API for evaluating and subsetting solved ADCP fields.
    %   This class intentionally contains only generic operations. Project-
    %   specific imports, figure styling, and publication scripts belong in
    %   a separate analysis repository.

    methods(Static)
        function grid = makeGrid(limits, resolution)
            %MAKEGRID Create an evaluation grid for a Solution object.
            %   LIMITS must contain fields t, n, and sig, each a two-element
            %   numeric vector. RESOLUTION is [nt nn nsig]. Times use MATLAB
            %   datenum values, as expected by Solution.evaluate.
            arguments
                limits struct
                resolution (1,3) double {mustBeInteger, mustBePositive}
            end
            requiredFields = {'t', 'n', 'sig'};
            assert(all(isfield(limits, requiredFields)), ...
                'ADCPtools:PostProcessing:InvalidLimits', ...
                'limits must contain t, n, and sig fields.')

            grid.t = linspace(limits.t(1), limits.t(2), resolution(1));
            grid.n = linspace(limits.n(1), limits.n(2), resolution(2));
            grid.sig = linspace(limits.sig(1), limits.sig(2), resolution(3));
            [grid.T, grid.N, grid.Sig] = ndgrid(grid.t, grid.n, grid.sig);
        end

        function values = evaluate(solution, grid, solutionIndices)
            %EVALUATE Evaluate all model components on a grid.
            %   VALUES is a cell array of size nSolutions-by-nComponents.
            arguments
                solution
                grid struct
                solutionIndices (1,:) double {mustBeInteger, mustBePositive} = 1
            end
            requiredFields = {'T', 'N', 'Sig'};
            assert(all(isfield(grid, requiredFields)), ...
                'ADCPtools:PostProcessing:InvalidGrid', ...
                'grid must be created with postprocessing.Analysis.makeGrid.')

            raw = solution.evaluate(solutionIndices, T=grid.T(:), ...
                N=grid.N(:), Sig=grid.Sig(:), extrapolate=true);
            values = cell(numel(solutionIndices), size(raw, 2));
            outputSize = size(grid.T);
            for component = 1:size(raw, 2)
                for index = 1:size(raw, 3)
                    values{index, component} = reshape(raw(:, component, index), outputSize);
                end
            end
        end

        function [clippedTime, indices] = clipTime(time, limits, paddingDays)
            %CLIPTIME Select datetimes within limits, with optional padding.
            arguments
                time (:,1) datetime
                limits (1,2) datetime
                paddingDays (1,1) double {mustBeNonnegative} = 0
            end
            assert(limits(1) <= limits(2), ...
                'ADCPtools:PostProcessing:InvalidTimeLimits', ...
                'The first time limit must not exceed the second.')
            lower = limits(1) - days(paddingDays);
            upper = limits(2) + days(paddingDays);
            indices = time >= lower & time <= upper;
            clippedTime = time(indices);
        end
    end
end
