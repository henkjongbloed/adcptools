function tf = load_loess_package()
% Load loess package
%
%   tf = helpers.load_loess_package() loads the loess package if it was not 
%   loaded yet. Returns whether the loess package is available after the 
%   call to the function.

    % Case loess exists and runs
    tf = loess_exists && loess_runs;
    if tf
        return
    end

    %adcptools_path = helpers.adcptools_root;
    loess_path = fullfile(helpers.adcptools_root, 'src', 'processing', 'loess'); 


    % If loess does not exist, add path
    if ~loess_exists
        addpath(loess_path);
        cd(loess_path)
    end

    % if loess does not exist and run, and the compile script exist,
    % compile
    if ~(loess_exists && loess_runs) && exist("compile_loess.m",'file') == 2
        current_path = pwd;
        cd(loess_path)
        try
            compile_loess;
        catch err
            warning(['Tried to compile loess but failed with error:\n',...
                err.message])
        end
        cd(current_path);
    end
  

    % check if loess exists and if it runs
    tf = loess_exists && loess_runs;
end


function tf = loess_exists()
    tf = exist(['loess.', mexext],'file') == 3;
end

function tf = loess_runs()
    try
        loess
    catch err
        tf = strcmp(err.identifier,'loess:nargin');
    end
end
