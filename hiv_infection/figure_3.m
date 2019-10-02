%% Figure 3: virus accumulation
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
set(groot, 'defaultFigurePosition',[0 0 0.8 0.6]);
fig = figure();
%%
% loading component sensitivities and loadings
sensitivities = csvread('sensitivities.csv');
component_loadings = csvread('component_loadings.csv');
%%
% loading parameter subspace:
% rows are parameter sets, columns are 8 log parameters, 8 components, 
% log time integrated AUC
params_and_features = csvread('subspace.csv');
%%
% computing sensitivities to individual parameters
parameter_behavior_correlation = corrcoef([params_and_features(:,1:8) params_and_features(:,17)]);
parameter_sensitivities = abs(parameter_behavior_correlation(1:end-1,end));
csvwrite('parameter_sensitivities.csv',parameter_sensitivities)
%%
% top panel
% component sensitivities bar plot
subplot(6,8,linspace(1,24,24))

plot([0 8],[0.2 0.2],'k')
hold on
plot([0 8],[0.4 0.4],'k')
plot([0 8],[0.6 0.6],'k')
plot([0 8],[0.8 0.8],'k')

bar_locations = [0.25 1.27 2.30 3.33 4.36 5.39 6.42 7.45];
bar(bar_locations, sensitivities, 0.25, 'FaceColor', colors(2,:))

title('Sensitivity of Virus Accumulation','FontSize',title_sz)
set(gca,'linewidth',2);
xlim([0 8]);
ylim([0 1]);
set(gca,'xtick',bar_locations,'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
ylabel('Sensitivity (R value)','FontSize',title_sz);
%%
% components vs. behavior density corrplots

labels = {'1st Comp','2nd Comp','3rd Comp','4th Comp','5th Comp','6th Comp','7th Comp','Last Comp'};

% 1st component
n = 9;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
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
n = 10;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{2},'FontSize',tick_sz)

% 3rd component
n = 11;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{3},'FontSize',tick_sz)

% 4th component
n = 12;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{4},'FontSize',tick_sz)

% 5th component
n = 13;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{5},'FontSize',tick_sz)

% 6th component
n = 14;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{6},'FontSize',tick_sz)

% 7th component
n = 15;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.FontSize = tick_sz_sm;
title(labels{7},'FontSize',tick_sz)

% last component
n = 16;
subplot(6,8,16+n)
histogram2(params_and_features(:,n),params_and_features(:,17),[20,20],'DisplayStyle','tile','ShowEmptyBins','on','EdgeAlpha',0)
set(gca,'linewidth',2);
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz_sm);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz_sm);
c = colorbar;
c.Label.String = 'Samples/bin';
c.FontSize = tick_sz_sm;
c.Label.FontSize = tick_sz;
title(labels{8},'FontSize',tick_sz)
%%
% component parameter weights
subplot(6,8,linspace(33,48,16))

plot([0 8],[-0.5 -0.5],'k')
hold on
plot([0 8],[0.5 0.5],'k')

bar_locations = [0.25 1.27 2.35 3.37 4.42 5.43 6.46 7.47 7]; % last x val to fix bar spacing
labels = {'s','muT','r','k1','k2','mub','Nv','muV'};
b = bar(bar_locations,[component_loadings.'; NaN(1,length(component_loadings(1,:)))]);

legend(b,labels,'Location','southeast','Orientation','horizontal','FontSize',0.7*title_sz_sm)
set(gca,'linewidth',2);
xlim([0 8]);
ylim([-1 1]);
set(gca, 'xtick',[],'xticklabels',[]);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);
ylabel('Parameter Weights','FontSize',title_sz_sm);
%%
saveas(fig, 'fig_3.png')
n = length(params_and_features(:,1))