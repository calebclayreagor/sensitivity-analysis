%% Figure 7: gpcr maximum response
%%
clearvars;
%%
% manually change the label and title font size
title_sz = 16;
title_sz_sm = 14;
% manually change the tick label size
tick_sz = 14;
tick_sz_sm = 10;
%%
% setting colormap
cmap = 'parula';
colors = parula;
%%
% initializing figure
set(groot, 'defaultFigureUnits','normalized');
set(groot, 'defaultFigurePosition',[0 0 1 1]);
fig = figure();
%%
% loading component sensitivities and loadings
sensitivities = csvread('sensitivities_behavior_2.csv');
component_loadings = csvread('component_loadings_behavior_2.csv');
%%
% loading parameter subspace:
% rows are parameter sets, columns are 17 log parameters, 17 components, 
% 5 regression variables, log bandwidth, log maximum response
params_and_features = csvread('subspace_behavior_2.csv');
%%
% center of fold changes, from Yao et al.
ref_vals = [1,0.0083,1.25,1,0.5,1.25,1,0.4,0.13,0.0823,150,10,0.4,575,5.2,45,2];
%%
% translating parameter values to log10 fold change values
params = zeros(length(params_and_features(:,1)),17);
for i = 1:17
    params(:,i) = log10(10.^params_and_features(:,i)/ref_vals(i));
end
%%
% loading full parameter space and conducting initial filtering for each behavior
% before illustrating subspace selection for behavior 2:
% rows are parameter sets, columns are 17 raw parameters, 5 regression
% variables, start, end of bandwidth
params_and_features_full = csvread('parameter_space.csv');
bandwidths_1 = params_and_features_full(:,24)-params_and_features_full(:,23);
maximum_responses_2 = params_and_features_full(:,21)-params_and_features_full(:,18);
%%
% Initial Filtering: Behaviors 1 & 2
% NaN if EC50 <= EC10
ec50_ec10 = find(params_and_features_full(:,20) <= params_and_features_full(:,23));
bandwidths_1(ec50_ec10) = NaN;
maximum_responses_2(ec50_ec10,:) = NaN;
% NaN if EC90 <= EC50
ec90_ec50 = find(params_and_features_full(:,24) <= params_and_features_full(:,20));
bandwidths_1(ec90_ec50) = NaN;
maximum_responses_2(ec90_ec50,:) = NaN;
% NaN if dose-response slope is negative
neg_slope = find(params_and_features_full(:,19) < 0);
bandwidths_1(neg_slope) = NaN;
maximum_responses_2(neg_slope,:) = NaN;
% NaN if bandwidth = 0
zero_bandwidth = find(bandwidths_1 == 0);
bandwidths_1(zero_bandwidth) = NaN;
maximum_responses_2(zero_bandwidth,:) = NaN;
% NaN if max response = 0
max_min = find(maximum_responses_2 == 0);
bandwidths_1(max_min) = NaN;
maximum_responses_2(max_min,:) = NaN;
% log transforming behavior
log_behavior = log10(maximum_responses_2);
%%
% upper panel
% component sensitivities bar plot (comps 1,2,5,9,10,13-17)
subplot(9,10,linspace(1,30,30))

plot([0 10],[0.2 0.2],'k')
hold on
plot([0 10],[0.4 0.4],'k')
plot([0 10],[0.6 0.6],'k')
plot([0 10],[0.8 0.8],'k')

bar_locations = [0.25 1.27 2.30 3.32 4.35 5.38 6.40 7.43 8.45 9.46];
bar(bar_locations, [sensitivities(1:2); sensitivities(5); sensitivities(9:10); sensitivities(13:17)], 0.25, 'FaceColor', colors(2,:))

title('Sensitivity of GPCR Maximum Response','FontSize',title_sz)
set(gca,'linewidth',2);
xlim([0 10]);
ylim([0 1]);
set(gca,'xtick',bar_locations,'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
ylabel('Sensitivity (R value)','FontSize',title_sz);
%%
% components vs. behavior density corrplots (comps 1,2,5,9,10,13-17)

labels = {'1st Comp','2nd Comp','5th Comp','9th Comp','10th Comp','13th Comp','14th Comp','15th Comp','16th Comp','Last Comp'};

% 1st component
n = 18;
subplot(9,10,13+n)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
ylabel('Behavior','FontSize',title_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{1},'FontSize',tick_sz)

% 2nd component
n = 19;
subplot(9,10,13+n)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{2},'FontSize',tick_sz)

% 5th component
n = 22;
subplot(9,10,13+n-2)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{3},'FontSize',tick_sz)

% 9th component
n = 26;
subplot(9,10,13+n-5)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{4},'FontSize',tick_sz)

% 10th component
n = 27;
subplot(9,10,13+n-5)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{5},'FontSize',tick_sz)

% 13th component
n = 30;
subplot(9,10,13+n-7)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{6},'FontSize',tick_sz)

% 14th component
n = 31;
subplot(9,10,13+n-7)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{7},'FontSize',tick_sz)

% 15th component
n = 32;
subplot(9,10,13+n-7)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{8},'FontSize',tick_sz)

% 16th component
n = 33;
subplot(9,10,13+n-7)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{9},'FontSize',tick_sz)

% last component
n = 34;
subplot(9,10,13+n-7)
histogram2(params_and_features(:,n),params_and_features(:,41),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.Label.String = 'Samples/bin';
c.FontSize = tick_sz_sm;
c.Label.FontSize = tick_sz;
title(labels{10},'FontSize',tick_sz)
%%
% component parameter weights (comps 1,2,5,9,10,13-17)
subplot(9,10,linspace(41,60,20))

plot([0 10],[-0.5 -0.5],'k')
hold on
plot([0 10],[0.5 0.5],'k')

parameter_weights = [component_loadings(:,1:2).'; component_loadings(:,5).'; component_loadings(:,9:10).'; component_loadings(:,13:17).'];

bar_locations = [0.39 1.28 2.32 3.34 4.38 5.40 6.44 7.47 8.5 9.53];
labels = {'Kon,ATP','Katp','Koff,PLC','Vplc','Kip3','Koff,IP3','a','dinh','d1','d5','Be','Ke','k3','eta1','eta2','eta3','c0'};
b = bar(bar_locations,parameter_weights);

legend(b,labels,'Location','southeast','Orientation','horizontal','FontSize',0.9*title_sz_sm)
set(gca,'linewidth',2);
xlim([0 10]);
ylim([-1 1]);
set(gca, 'xtick',[],'xticklabels',[]);
set(gca, 'ytick',[-1 -0.5 0 0.5 1],'yticklabels',[-1 -0.5 0 0.5 1],'fontsize',tick_sz);
ylabel('Parameter Weights','FontSize',title_sz_sm);
%%
% lower left panel
% behavior distribution and subspace selection
subplot(9,10,[61 62 63 64 71 72 73 74 81 82 83 84])

% plot full distribution
h = histogram(log_behavior,43,'Normalization','probability','FaceColor',colors(42,:),'FaceAlpha',1);
hold on

lower_lim = min(params_and_features(:,end));
upper_lim = max(params_and_features(:,end));

% plot distribution outside of subspace over top in different color
idx_1 = find(log_behavior > lower_lim);
idx_2 = find(log_behavior < upper_lim);
responses_below_selection = log_behavior;
responses_above_selection = log_behavior;
responses_below_selection(idx_1) = NaN;
responses_above_selection(idx_2) = NaN;
histogram(responses_below_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)
histogram(responses_above_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)

% plot lines over bins at filter values
bin_edge_dist_lower = h.BinEdges - lower_lim;
bin_edge_dist_upper = h.BinEdges - upper_lim;
bin_edge_dist_lower(bin_edge_dist_lower < 0) = NaN;
bin_edge_dist_upper(bin_edge_dist_upper < 0) = NaN;
[~,lower_bin_idx] = min(bin_edge_dist_lower);
[~,upper_bin_idx] = min(bin_edge_dist_upper);
plot([mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)]) mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)])], [0 0.08], '-r','LineWidth',9)
plot([mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)]) mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)])], [0 0.08], '-r','LineWidth',9)

title('Subspace Selection','FontSize',title_sz)
ylim([0 0.08])
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
yticklabels(yt*100);
xlabel('Log10 Behavior (Maximum Response in uM)','FontSize',title_sz_sm);
ylabel('Frequency (Percent)','FontSize',title_sz_sm);
%%
% lower right panel
% parameter distributions in subspace

labels = {'Kon,ATP','Katp','Koff,PLC','Vplc','Kip3','Koff,IP3','a','dinh','d1','d5','Be','Ke','k3','eta1','eta2','eta3','c0'};

% Kon,ATP
n = 1;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
ylabel('Freq (%)','FontSize',title_sz_sm); % left column
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Katp
n = 2;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Koff,PLC
n = 3;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Vplc
n = 4;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Kip3
n = 5;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Koff,IP3
n = 6;
subplot(9,10,64+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% a
n = 7;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
ylabel('Freq (%)','FontSize',title_sz_sm); % left column
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% dinh
n = 8;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% d1
n = 9;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% d5
n = 10;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Be
n = 11;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% Ke
n = 12;
subplot(9,10,68+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% k3
n = 13;
subplot(9,10,72+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
ylabel('Freq (%)','FontSize',title_sz_sm); % left column
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% eta1
n = 14;
subplot(9,10,72+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% eta2
n = 15;
subplot(9,10,72+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% eta3
n = 16;
subplot(9,10,72+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);

% c0
n = 17;
subplot(9,10,72+n)
histogram(params(:,n),18,'Normalization','probability','FaceColor',b(n).CData(1,:),'FaceAlpha',1);
xlim([-1 1]);
ylim([0 0.1])
title(labels{n},'FontSize',tick_sz)
set(gca,'linewidth',1.5);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
%%
saveas(fig, 'fig_7.png')