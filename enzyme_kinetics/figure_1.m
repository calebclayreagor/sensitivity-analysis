%% Figure 1: enzymatic rate 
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
sensitivities_1 = csvread('sensitivities_case_1.csv');
sensitivities_2 = csvread('sensitivities_case_2.csv');
component_loadings_1 = csvread('component_loadings_case_1.csv');
component_loadings_2 = csvread('component_loadings_case_2.csv');
%%
% loading parameter subspaces:
% rows are parameter sets, columns are 5 log parameters, 5 components, 
% log d[P]/dt
params_and_features_1 = csvread('subspace_case_1.csv');
params_and_features_2 = csvread('subspace_case_2.csv');
%%
% loading full parameter space and conducting initial filtering for each case
% before illustrating subspace selection:
% rows are parameter sets, columns are 5 raw parameters, raw d[P]/dt
params_and_features = csvread('parameter_space.csv');
subspace_selection_1 = params_and_features;
subspace_selection_2 = params_and_features;
%%
% initial filtering: case 1
% NaN if S0 > 0.05*KM (where KM = (kcat + kr)/kf)
initial_conditions_1 = find(params_and_features(:,5) > 0.05*(params_and_features(:,3)+params_and_features(:,2))./params_and_features(:,1));
subspace_selection_1(initial_conditions_1,:) = NaN;
% log transforming behavior
log_behavior_1 = log10(subspace_selection_1(:,6));
%%
% initial filtering: case 2
% NaN if S0 < 1000*KM (where KM = (kcat + kr)/kf)
initial_conditions_2 = find(params_and_features(:,5) < 1000*(params_and_features(:,3)+params_and_features(:,2))./params_and_features(:,1));
subspace_selection_2(initial_conditions_2,:) = NaN;
% log transforming behavior
log_behavior_2 = log10(subspace_selection_2(:,6));
%%
% upper left panel
% component sensitivities bar plot (case 1: S0 << Km)
subplot(8,10,[1 2 3 4 5 11 12 13 14 15 21 22 23 24 25])

plot([0 5],[0.2 0.2],'k')
hold on
plot([0 5],[0.4 0.4],'k')
plot([0 5],[0.6 0.6],'k')
plot([0 5],[0.8 0.8],'k')

bar_locations = [0.25 1.31 2.35 3.40 4.45];
bar(bar_locations, sensitivities_1, 0.25, 'FaceColor', colors(2,:))

title('Sensitivity of Enzymatic Rate when S0 << Km','FontSize',title_sz)
set(gca,'linewidth',2);
xlim([0 5]);
ylim([0 1]);
set(gca,'xtick',bar_locations,'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
ylabel('Sensitivity (R value)','FontSize',title_sz);
%%
% components vs. behavior density corrplots

labels = {'1st Comp','2nd Comp','3rd Comp','4th Comp','Last Comp'};

% 1st component
n = 6;
subplot(8,10,25+n)
histogram2(params_and_features_1(:,n),params_and_features_1(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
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
n = 7;
subplot(8,10,25+n)
histogram2(params_and_features_1(:,n),params_and_features_1(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{2},'FontSize',tick_sz)

% 3rd component
n = 8;
subplot(8,10,25+n)
histogram2(params_and_features_1(:,n),params_and_features_1(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{3},'FontSize',tick_sz)

% 4th component
n = 9;
subplot(8,10,25+n)
histogram2(params_and_features_1(:,n),params_and_features_1(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{4},'FontSize',tick_sz)

% last component
n = 10;
subplot(8,10,25+n)
histogram2(params_and_features_1(:,n),params_and_features_1(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{5},'FontSize',tick_sz)
%%
% component parameter weights
subplot(8,10,[41 42 43 44 45 51 52 53 54 55])

plot([0 5],[-0.5 -0.5],'k')
hold on
plot([0 5],[0.5 0.5],'k')

bar_locations = [0.25 1.31 2.33 3.43 4.48 4]; % last x val to fix bar spacing
labels = {'kf','kr','kcat','E0','S0'};
b = bar(bar_locations,[component_loadings_1.'; NaN(1,length(component_loadings_1(1,:)))]);

legend(b,labels,'Location','southeast','Orientation','horizontal','FontSize',title_sz_sm)
set(gca,'linewidth',2);
xlim([0 5]);
ylim([-1 1]);
set(gca, 'xtick',[],'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
ylabel('Parameter Weights','FontSize',title_sz_sm);
%%
% lower left panel
% behavior distribution and subspace selection
subplot(8,10,[61 62 63 64 65 71 72 73 74 75])

% plot full distribution
h = histogram(log_behavior_1,50,'Normalization','probability','FaceColor',colors(42,:),'FaceAlpha',1);
hold on

lower_lim = min(params_and_features_1(:,end));
upper_lim = max(params_and_features_1(:,end));

% plot distribution outside of subspace over top in different color
idx_1 = find(log_behavior_1 > lower_lim);
idx_2 = find(log_behavior_1 < upper_lim);
responses_below_selection = log_behavior_1;
responses_above_selection = log_behavior_1;
responses_below_selection(idx_1) = NaN;
responses_above_selection(idx_2) = NaN;
histogram(responses_below_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)
histogram(responses_above_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)

% plot lines at filter values
bin_edge_dist_lower = h.BinEdges - lower_lim;
bin_edge_dist_upper = h.BinEdges - upper_lim;
bin_edge_dist_lower(bin_edge_dist_lower < 0) = NaN;
bin_edge_dist_upper(bin_edge_dist_upper < 0) = NaN;
[~,lower_bin_idx] = min(bin_edge_dist_lower);
[~,upper_bin_idx] = min(bin_edge_dist_upper);
plot([mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)]) mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)])], [0 0.01], '-r','LineWidth',9.5)
plot([mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)]) mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)])], [0 0.01], '-r','LineWidth',9.5)

title('Subspace Selection','FontSize',title_sz)
ylim([0 0.01])
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
yticklabels(yt*100);
xlabel('Log10 Behavior (d[P]/dt in uM/s)','FontSize',title_sz_sm);
ylabel('Frequency (Percent)','FontSize',title_sz_sm);
%%
% upper right panel
% component sensitivities bar plot (case 2: S0 >> Km)
subplot(8,10,[6 7 8 9 10 16 17 18 19 20 26 27 28 29 30])

plot([0 5],[0.2 0.2],'k')
hold on
plot([0 5],[0.4 0.4],'k')
plot([0 5],[0.6 0.6],'k')
plot([0 5],[0.8 0.8],'k')

bar_locations = [0.25 1.31 2.35 3.40 4.45];
bar(bar_locations, sensitivities_2, 0.25, 'FaceColor', colors(2,:))

title('Sensitivity of Enzymatic Rate when S0 >> Km','FontSize',title_sz)
set(gca,'linewidth',2);
xlim([0 5]);
set(gca,'xtick',bar_locations,'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
set(gca, 'yticklabels', [])
%%
% components vs. behavior density corrplots

labels = {'1st Comp','2nd Comp','3rd Comp','4th Comp','Last Comp'};

% 1st component
n = 6;
subplot(8,10,30+n)
histogram2(params_and_features_2(:,n),params_and_features_2(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{1},'FontSize',tick_sz)

% 2nd component
n = 7;
subplot(8,10,30+n)
histogram2(params_and_features_2(:,n),params_and_features_2(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{2},'FontSize',tick_sz)

% 3rd component
n = 8;
subplot(8,10,30+n)
histogram2(params_and_features_2(:,n),params_and_features_2(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{3},'FontSize',tick_sz)

% 4th component
n = 9;
subplot(8,10,30+n)
histogram2(params_and_features_2(:,n),params_and_features_2(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{4},'FontSize',tick_sz)

% last component
n = 10;
subplot(8,10,30+n)
histogram2(params_and_features_2(:,n),params_and_features_2(:,11),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.Label.String = 'Samples/bin';
c.FontSize = tick_sz_sm;
c.Label.FontSize = tick_sz;
title(labels{5},'FontSize',tick_sz)
%%
% component parameter weights
subplot(8,10,[46 47 48 49 50 56 57 58 59 60])

plot([0 5],[-0.5 -0.5],'k')
hold on
plot([0 5],[0.5 0.5],'k')

bar_locations = [0.25 1.31 2.33 3.43 4.48 4]; % last x val to fix bar spacing
labels = {'kf','kr','kcat','E0','S0'};
b = bar(bar_locations,[component_loadings_2.'; NaN(1,length(component_loadings_2(1,:)))]);

legend(b,labels,'Location','southeast','Orientation','horizontal','FontSize',title_sz_sm)
set(gca,'linewidth',2);
xlim([0 5]);
ylim([-1 1]);
set(gca, 'xtick',[],'xticklabels',[]);
set(gca,'yticklabels',[]);
%%
% lower right panel
% behavior distribution and subspace selection
subplot(8,10,[66 67 68 69 70 76 77 78 79 80])

% plot full distribution
h = histogram(log_behavior_2,50,'Normalization','probability','FaceColor',colors(42,:),'FaceAlpha',1);
hold on

lower_lim = min(params_and_features_2(:,end));
upper_lim = max(params_and_features_2(:,end));

% plot distribution outside of subspace over top in different color
idx_1 = find(log_behavior_2 > lower_lim);
idx_2 = find(log_behavior_2 < upper_lim);
responses_below_selection = log_behavior_2;
responses_above_selection = log_behavior_2;
responses_below_selection(idx_1) = NaN;
responses_above_selection(idx_2) = NaN;
histogram(responses_below_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)
histogram(responses_above_selection,'Normalization','probability','FaceColor',colors(2,:),'FaceAlpha',1,'BinEdges',h.BinEdges)

% plot lines at filter values
bin_edge_dist_lower = h.BinEdges - lower_lim;
bin_edge_dist_upper = h.BinEdges - upper_lim;
bin_edge_dist_lower(bin_edge_dist_lower < 0) = NaN;
bin_edge_dist_upper(bin_edge_dist_upper < 0) = NaN;
[~,lower_bin_idx] = min(bin_edge_dist_lower);
[~,upper_bin_idx] = min(bin_edge_dist_upper);
plot([mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)]) mean([h.BinEdges(lower_bin_idx-1),h.BinEdges(lower_bin_idx)])], [0 0.01], '-r','LineWidth',9.5)
plot([mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)]) mean([h.BinEdges(upper_bin_idx-1),h.BinEdges(upper_bin_idx)])], [0 0.01], '-r','LineWidth',9.5)

title('Subspace Selection','FontSize',title_sz)
ylim([0 0.01])
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
yticklabels(yt*100);
set(gca, 'yticklabels',[])
xlabel('Log10 Behavior (d[P]/dt in uM/s)','FontSize',title_sz_sm);
%%
saveas(fig, 'fig_1.png')