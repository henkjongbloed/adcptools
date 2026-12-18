%% Path management
addpath(genpath('C:\Users\jongb013\Documents\PHD\2-Programming\Tools\adcptools')); %path to ADCPTools
DP = 'C:\Users\jongb013\Documents\PHD\5-Projects\Ariane\data\quebec'; %path to data

%% Loading in the data

% ADCP data
dat = rdi.readDeployment('Quebec_0_000', DP);

% water level data
load('C:\Users\jongb013\Documents\PHD\5-Projects\Ariane\data\Donnees_validation\Donnees_validation\2009\marégraphes_h_2009_HNE_NMM_3min\marégraphes_h_2009_HNE_NMM_3min\3250Lauzon2009_HNE_NMM_3min.mat')

%% Construct VMADCP object and initial inspection

V = rdi.VMADCP(dat);
V.horizontal_position_provider = HorizontalPositionFromBottomTracking; % This data set uses bottom tracking (see EX1_Basics.m)


%% Waterlevel

% This is a tidal dataset, we are interested in the tidal patterns in the
% data. Therefore, we fit the M2 and M4 tidal constituents. A subtidal
% component is always included.

constituents = {'M2', 'M4'};

% Filter out possible bad data
filt = ~isnan(h);

% Use a tidal model to fit water level data.
water_level = VaryingWaterLevel(datetime(t(filt), 'ConvertFrom', 'datenum'), h(filt));
water_level.model = TidalScalarModel(constituents = constituents);
water_level.model.scalar_name = 'eta';

% Estimate the magnitude of prescribed tidal consituents of the water level
% evelevation.

water_level.get_parameters();

%% Incorporate water level object in VMADCP object and construct bathymetry

V.water_level_object = water_level;

V.filters = Filter;

figure;
hold on
V.plot_all

B = BathymetryScatteredPoints(V);

B.interpolator.span = .001;
figure;
B.plot

%% Select portion of dataset for analysis

[ef, xs] = cross_section_selector(V);

%% Mesh for solving using the Vermeulen et al. (2014) method

mesh_maker = SigmaZetaMeshFromVMADCP(ef, xs, B, 'NoExpand', V);
mesh = mesh_maker.get_mesh(resn = 50, resz = 15);

% plot
mesh.plot()

%% Emprical model: TaylorTidalVelocityModel

opts = SolverOptions(extrapolate_vert = 0, lat_weight_factor = 10); % possibly modify
%opts.force_zero = [1 1 1 1 1];

% Empirical model: TaylorTidalVelocityModel;
flow_model = TaylorTidalVelocityModel; % possibly modify to enter desired empirical model formulation

% prescribe temporal resolution (must be same as for the waterlevel)
flow_model.constituents = constituents;

% prescribe spatial expansion for (u,v,w)
flow_model.n_order = [1 1 1];
flow_model.s_order = [1 1 1];
flow_model.sigma_order = [1 1 1];

%% Solver options and regularization - See EX6 for more details
flow_regs = regularization.Velocity.get_all_regs(mesh, B, xs, flow_model, opts, 'NoExpand', V);

% Bulk regularization parameter % possibly modify
lc = 1000.0;
flow_regs(1).weight =  lc;
flow_regs(2).weight =  lc;
flow_regs(3).weight =  lc;
flow_regs(4).weight =  lc;
flow_regs(5).weight =  lc;


%% Obtain and plot the solution for the flow
flow_solv = LocationBasedVelocitySolver(mesh, B, xs, ef, flow_model, opts, 'NoExpand', V, flow_regs); 
flow_solv.rotation = xs.angle;
flow = flow_solv.get_solution();

%% End
 
flow.plot_solution()