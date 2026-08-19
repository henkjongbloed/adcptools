%% Example 3: perform a first quality check
% Run this before selecting data or solving a velocity field.

exampleDirectory = fileparts(mfilename('fullpath'));
toolboxRoot = fileparts(exampleDirectory);
addpath(toolboxRoot)
dataDirectory = fullfile(toolboxRoot, 'doc', 'sample_data', ...
    'rdi_muara_muntai_bend');

rawDeployment = rdi.readDeployment('trans', dataDirectory);
adcp = rdi.VMADCP(rawDeployment);

figure('Name', 'Instrument orientation')
adcp.plot_orientations
figure('Name', 'Velocity profiles')
adcp.plot_velocity
figure('Name', 'Backscatter profiles')
adcp.plot_backscatter

% Review unexpected tilts, navigation jumps, velocity artefacts, and gaps
% before proceeding. Do not silently discard data at this stage.
