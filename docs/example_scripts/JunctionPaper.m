%% ADCP data: PAPER 3
clearvars

% Aggregate regularization parameters
l = [50];

% Datasets to analyze
didx = 1:2; % dataset indices
bidx = 1:3; % branch indices
[lf, ls, ures, sres, evres, dname, bname, flow, salt, F, D, DF, AF, NF, US, adcp, ctd, h] = preallo(l);

for di = didx
    [adcp{di}, ctd{di}, h{di}] = import_data2(dname{di});
    for bi = bidx
        [flow{di}{bi}, salt{di}{bi}] = solve_flow_salinity(dname{di}, bi, adcp{di}, ctd{di}, h{di}, lf, ls, ures, sres); % Solve for flow and salinity using the ADCPTools
    end
end


%% Evaluate solution and compute instantaneous flux.

% Order of variables:
% dataset_idx - branch_idx - var_idx (u, s, f) - reg_idx
% E.G. F{1}{1}{1}{2, 3}  : dataset 1, branch 1, variable 1 (u, s, f)
% reg_pars 2, component 3 (which is w)
for di = didx %branch
    Tlim{di} = get_Tlim(flow{di}, bidx); % temporal limits of the problem
    for bi = bidx
        [F{di}{bi}{1}, F{di}{bi}{2}, D{di}{bi}] = get_us(flow{di}{bi}, salt{di}{bi}, evres, 1:numel(l), Tlim{di});
        for ri = 1:size(lf, 1)
            for c = 1:3 %three components of the velocity to obtain a 3D flux
                F{di}{bi}{3}{ri, c} = F{di}{bi}{1}{ri, c}.*F{di}{bi}{2}{ri, 1}; % u times s.
            end
        end
    end
end

%% Decompose solution - only u, s and f
% NH{di}{bi} = D{di}{bi}.decompose_product_diag(DH{di}{bi}, DH{di}{bi});

for di = didx %junction index
    for bi = bidx %branch index
        for vi = 1:3 %Flow, Salt, Flux
            for ri = 1:size(lf, 1) % reg pars
                for c = 1:size(F{di}{bi}{vi}, 2) %component x,y,z
                    %                     disp(c)
                    [DF{di}{bi}{vi}{ri, c}, AF{di}{bi}{vi}{ri, c}] = D{di}{bi}.decompose_function(F{di}{bi}{vi}{ri, c}); % U-Flow, Salinity, Flux
                    NF{di}{bi}{vi}{ri, c} = D{di}{bi}.decompose_product_diag(DF{di}{bi}{vi}{ri, c}, DF{di}{bi}{vi}{ri, c}); % Norm of U, S, F
                end
            end
        end
    end
end

%% Full decomposition and correlation analysis
% figure
ri=1;
tiledlayout
for di = didx
    for bi = bidx
            % UU{di}{bi}{ri,1} = D{di}{bi}.get_prod_components_all(DF{di}{bi}{1}{ri, 1}, DF{di}{bi}{1}{ri, 1}); % Flow * Flow
            % SS{di}{bi}{ri,1} = D{di}{bi}.get_prod_components_all(DF{di}{bi}{2}{ri, 1}, DF{di}{bi}{2}{ri, 1}); % Salt * Salt
            % SF{di}{bi}{ri,1} = D{di}{bi}.get_prod_components_all(DF{di}{bi}{1}{ri, 1}, DF{di}{bi}{2}{ri, 1}); % Salt Flux
            %D{di}{bi}.plotUSF(UU{di}{bi}{ri,1}, 0:7)
            %D{di}{bi}.plotUSF(SS{di}{bi}{ri,1}, 0:7)
            nexttile;
            D{di}{bi}.plotUSF(SF{di}{bi}{ri,1}, 0:7)
    end
end
%% Plot 6 x 3 cross-sectional figures. Input
addpath("./plot")

didx = 2; % dataset 1

for bbb = 1:3
    %fig=makefigure(10,10);
    %fig.Color = "w";
    disp(strcat("Branch", num2str(bbb)))
    %plot_cross_sections(D{didx}{bbb}, F{didx}{bbb}, AF{didx}{bbb});
    plot_csa_cs(D{didx}{bbb}, F{didx}{bbb}, AF{didx}{bbb}, 8.5)
end

%%
disp('hey')
% t = tiledlayout(7, 3);
% 
% fi = figure;
% ncolor = 100;
% amax = max(abs([min(F, [], "all"), max(F, [], "all")]));
% levels = linspace(-amax, amax, ncolor);
% % plot contourf
% [~,ha]=contourf(squeeze(X.Y(1,:,:))', squeeze(X.Z(1,:,:))',...
%     squeeze(F(1,:,:))' , levels, "LineColor",'none');
% colorbar;
% title(name)
% cm=colormap(gca, helpers.cmaps("velmap"));
% clim([-amax, amax])
% ylim([min(X.Z, [], 'all'), max(X.Z, [], 'all')])
% set(gca, 'XDir','reverse') % Very important
% for tim = 1:1:size(F,1)
%     frame = getframe(fi);
%     im = frame2im(frame);
%     ha.YData = squeeze(X.Z(tim,:,:))';
%     ha.ZData = squeeze(F(tim,:,:))';
%     if tim == 1
%         [imind,cm] = rgb2ind(im,256);
%         if sav
%             imwrite(imind, cm, filename, 'gif', 'Loopcount', inf);
%         end
%     else
%         imind = rgb2ind(im, cm);
%         if sav
%             imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append');
%         end
%     end
%     pause(.2)
% end

%% Plot Net Balance
 %fig=makefigure(8,14)
 addpath('.\plot')
fig=makefigure(8.5,1.5*8.5);
plot_NetSaltBalance(didx, bidx, SF, D, bname)
%fontsize(fig, 10, "points")

%% Tidal salt balance
% fig=makefigure(8.5/2,8.5/4);
fig=makefigure(8.5,1.5*8.5);
plot_TidalSaltBalance(didx, bidx, AF, D, bname)

%% Water balance

% fig=makefigure(8.5/2,8.5/4);
fig=makefigure(8.5,1.5*8.5);
plot_Tidal_NetWaterBalance(didx, bidx, AF, D, bname)
%% 1D tide: Resolved vs unresolved.
fig=makefigure(8,8);
[resolved, unresolved, perc] = plot_1DT(fig, didx, bidx, D, bi, SF, ri, bname);
%fontsize(fig, 10, "points")
%% Idealized 2DV
fig=makefigure(8,8);
[resolved, unresolved, perc] = plot_2DV(fig, didx, bidx, SF, ri, D, bname, resolved, unresolved, perc);
%fontsize(fig, 10, "points")
%% Plot 1D transports
plot_1D_transports(didx, bidx, SF, ri, D, bname, UU);
%% Plot 1D transports Salt Flux
%fig=makefigure(16,8)
plot_1D_tidalTransport(didx, bidx, SF, ri, D, bname, UU);
%fontsize(fig, 10, "points")
%% Plot Net Salt Flux
%fig=makefigure(18,8)

plot_NetSaltFlux(didx, bidx, SF, bname)
%fontsize(fig, 10, "points")


%% Plot some components t-sigma (z) and y-t
% quick_inspect_plot(2, [1, 3], lf, D, DF, AF, c);
%% Plot sigma averaged HC
treal = HAK_ty_plot(D, AF);
%% Plot y-averaged NM (t - z plot)
%NM_tsig_plot(treal, D, AF);
%% Section 1b of the results: Instantaneous 3D dynamics
evaluate_strat(didx, bidx, lf, F, D, AF);
%% Section 2 of the results: Norms of flow and salinity, INSTANTANEOUS
NF = norms_bar_instantaneous_plot(D, didx, bidx, lf, NF);
%% Section 2 of the results: Norms of flow and salinity, RESIDUAL
%norms_bar_plot(didx, lf, bidx, NF);
%% 1D plots
csa_strat_plot(didx, bidx, F, D, AF);
%% Plot subtidal dynamics with top view
residual_top_plot(didx, bidx, flow, salt, F, D, AF);

%% Make only legends and colorbars for salinity

make_legends_colorbars()



%% save figs
% save_figs("./bin")

