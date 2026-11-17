%% Example 4: configure a vertical datum for vessel-mounted ADCP data
% A water level and the transducer depth define vertical positioning.

exampleDirectory = fileparts(mfilename('fullpath'));
toolboxRoot = fileparts(exampleDirectory);
addpath(toolboxRoot)
dataDirectory = fullfile(toolboxRoot, 'doc', 'sample_data', ...
    'rdi_muara_muntai_bend');

rawDeployment = rdi.readDeployment('trans', dataDirectory);
adcp = rdi.VMADCP(rawDeployment);

% Replace these values with survey metadata for your deployment.
transducerDepth = 0.4; % metres below the water surface
waterLevelDatum = 0;   % metres relative to your chosen vertical datum
adcp.depth_transducer = transducerDepth;
adcp.water_level_object = ConstantWaterLevel(waterLevelDatum);

figure('Name', 'Velocity with configured vertical datum')
adcp.plot_velocity

% For a tidal deployment, replace ConstantWaterLevel with VaryingWaterLevel.
