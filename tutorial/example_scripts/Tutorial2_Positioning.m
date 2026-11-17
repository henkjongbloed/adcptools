%% Example 2: read an RDI vessel-mounted deployment
% This example is portable: replace only the two configuration values below.

exampleDirectory = fileparts(mfilename('fullpath'));
toolboxRoot = fileparts(exampleDirectory);
addpath(toolboxRoot)

% For a first run, the bundled dataset is selected. Change these values for
% your own deployment; deploymentPrefix is the common beginning of its files.
dataDirectory = fullfile(toolboxRoot, 'doc', 'sample_data', ...
    'rdi_muara_muntai_bend');
deploymentPrefix = 'trans';

assert(isfolder(dataDirectory), 'ADCPtools:ExampleDataMissing', ...
    'Data directory not found: %s', dataDirectory)

rawDeployment = rdi.readDeployment(deploymentPrefix, dataDirectory);
adcp = rdi.VMADCP(rawDeployment);

fprintf('Loaded %d ensembles from %s.\n', adcp.nensembles, dataDirectory)
figure('Name', 'ADCP track')
adcp.plot_track
