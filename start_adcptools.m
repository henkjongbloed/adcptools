function start_adcptools()
    % Add path to adcptools and subfolders.
    % ./src/+helpers/adcptools_root() is used by adcptools once started.

    toolboxRoot = fileparts(mfilename('fullpath'));
    
    addpath(genpath(fullfile(toolboxRoot)));
    %savepath; % Only possible with admin rights.
    fprintf('ADCPTools added to MATLAB path: %s.\n', toolboxRoot);
end