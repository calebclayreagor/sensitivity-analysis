%% Figure 5: methods example
%%
clearvars;
%%
% manually change index number of example parameter set for methods example
idx = 28; % loading parameter space before filtering, so many will look weird
%%
% manually change the label and title font size
title_sz = 16;
% manually change the tick label size
tick_sz = 15;
%%
% setting colormap
cmap = 'parula';
colors = parula;
%%
% initializing figure
set(groot, 'defaultFigureUnits','normalized');
set(groot, 'defaultFigurePosition',[0 0 1 0.3]);
fig = figure();
%%
% loading parameter space:
% rows are parameter sets, columns are 17 parameters, 5 regression variables, 
% start, end of bandwidth
params_and_features = csvread('parameter_space.csv');
%%
% obtaining calcium timecourse for selected example parameter set
pulses = linspace(0.05,50,1000); % ligand pulse concentrations
pulses = pulses';
equil_time = 0:5000;
equil_time = equil_time(:); % equilibration timepoints
pulse_time = 1:10;
pulse_time = pulse_time(:); % ligand pulse timepoints
wash_time = 1:110;
wash_time = wash_time(:); % buffer wash timepoints
calcium_log = simulate(pulses,equil_time,pulse_time,wash_time,[params_and_features(idx,1:17),0]);
calcium_log = calcium_log - params_and_features(idx,18); % removing baseline
%%
% extracting peak calcium responses from each ligand pulse
[peaks,locations] = findpeaks(calcium_log,'MinPeakProminence',.001);
%%
% left panel
% peaks starting at start of bandwidth
subplot(1,4,1)
x_start_dose = params_and_features(idx,23); % dose val of frame start
dose_num = floor(x_start_dose/0.05); % dose number of frame start
x_start = dose_num*120; % time of frame start
x_end = x_start + 600; % time of frame end
plot(calcium_log,'Color',colors(2,:))
% adding markers to calcium peaks
for i = 1:length(peaks)
    hold on
    plot(locations(i),peaks(i),'gx')   
end
set(findall(gca, 'Type', 'Line'),'LineWidth',2);
% adding lines between simulations
for i = 1:1000
    hold on
    plot([i*120 i*120], [-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),-0.05*(max(calcium_log)-min(calcium_log))+min(calcium_log)], '-r','LineWidth',2)
end

% setting axis limits and labels
xlim([x_start x_end])
ylim([-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log) 1.2*(max(calcium_log)-min(calcium_log))+min(calcium_log)])
xlabel('Simulation Time (s)','FontSize',title_sz)
ylabel('Calcium (uM)','FontSize',title_sz)

set(gca,'linewidth',2)

% setting tick scales and labels
xticks(0:60:12000)
xtickangle(90);
xticklabels(repmat([0,60],1,1000));
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);

% adding legend
text(x_start+25,1.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Simulation Reset','Color','red','FontSize',tick_sz)
text(x_start+25,0.97*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Peak Response','Color','green','FontSize',tick_sz)
%%
% left middle panel
% peaks starting at half of bandwidth
subplot(1,4,2)
% x_start_dose = dose val of frame start
x_start_dose = floor((params_and_features(idx,23)+params_and_features(idx,24))/2);
dose_num = floor(x_start_dose/0.05); % dose number of frame start
x_start = dose_num*120; % time of frame start
x_end = x_start + 600; % time of frame end
plot(calcium_log,'Color',colors(2,:))
% adding markers to calcium peaks
for i = 1:length(peaks)
    hold on
    plot(locations(i),peaks(i),'gx')   
end
set(findall(gca, 'Type', 'Line'),'LineWidth',2);
% adding dashed lines between simulations
for i = 1:1000
    hold on
    plot([i*120 i*120], [-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),-0.05*(max(calcium_log)-min(calcium_log))+min(calcium_log)], '--r','LineWidth',2)
end

% setting axis limits and labels
xlim([x_start x_end])
ylim([-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log) 1.2*(max(calcium_log)-min(calcium_log))+min(calcium_log)])
xlabel('Simulation Time (s)','FontSize',title_sz)
ylabel('Calcium (uM)','FontSize',title_sz)
 
set(gca,'linewidth',2)

% setting tick scales and labels
xticks(0:60:12000)
xtickangle(90);
xticklabels(repmat([0,60],1,1000));
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);

% adding legend
text(x_start+25,1.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Simulation Reset','Color','red','FontSize',tick_sz)
text(x_start+25,0.97*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Peak Response','Color','green','FontSize',tick_sz)

% adding title
title('Example Simulation','FontSize',title_sz);
%%
% right middle panel
% peaks starting at end of bandwidth
subplot(1,4,3)
x_start_dose = params_and_features(idx,24); % dose val of frame start
dose_num = floor(x_start_dose/0.05); % dose numbber of frame start
x_start = dose_num*120; % time of frame start
x_end = x_start + 600; % time of frame end
plot(calcium_log,'Color',colors(2,:))
% adding markers to calcium peaks
for i = 1:length(peaks)
    hold on
    plot(locations(i),peaks(i),'gx')   
end
set(findall(gca, 'Type', 'Line'),'LineWidth',2);
% adding dashed lines between simulations
for i = 1:1000
    hold on
    plot([i*120 i*120], [-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),-0.05*(max(calcium_log)-min(calcium_log))+min(calcium_log)], '--r','LineWidth',2)
end

% setting axis limits and labels
xlim([x_start x_end])
ylim([-0.1*(max(calcium_log)-min(calcium_log))+min(calcium_log) 1.2*(max(calcium_log)-min(calcium_log))+min(calcium_log)])
xlabel('Simulation Time (s)','FontSize',title_sz)
ylabel('Calcium (uM)','FontSize',title_sz)

set(gca,'linewidth',2)

% setting tick scales and labels
xticks(0:60:12000)
xtickangle(90);
xticklabels(repmat([0,60],1,1000));
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);

% adding legend
text(x_start+25,1.1*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Simulation Reset','Color','red','FontSize',tick_sz)
text(x_start+25,0.97*(max(calcium_log)-min(calcium_log))+min(calcium_log),'Peak Response','Color','green','FontSize',tick_sz)
%%
% right panel
% plotting full dose-response curve from example parameter set, including
% dashed lines at EC10, EC90, minimum asymptote, maximum asymptote
subplot(1,4,4)

% dose-response function
syms f(x)
f(x) = params_and_features(idx,21)+(params_and_features(idx,18)-params_and_features(idx,21))/((1+(x/params_and_features(idx,20))^params_and_features(idx,19))^params_and_features(idx,22));

% response bandwidth
band_start = params_and_features(idx,23); % start of bandwidth: EC10
band_end = params_and_features(idx,24); % end of bandwidth: EC90

% plotting dose-response function
fplot(log10(x),f(x)-params_and_features(idx,18),[0.5*band_start 1.5*band_end],'LineWidth',3,'Color',colors(2,:))
hold on

% plotting response bandwidth and EC50
plot([log10(band_start) log10(band_start)], [-0.1*(params_and_features(idx,21)-params_and_features(idx,18)) 1.1*(params_and_features(idx,21)-params_and_features(idx,18))], '--r','LineWidth',2)
plot([log10(band_end) log10(band_end)], [-0.1*(params_and_features(idx,21)-params_and_features(idx,18)) 1.1*(params_and_features(idx,21)-params_and_features(idx,18))], '--r','LineWidth',2)
plot([log10(params_and_features(idx,20)) log10(params_and_features(idx,20))], [-0.1*(params_and_features(idx,21)-params_and_features(idx,18)) 1.1*(params_and_features(idx,21)-params_and_features(idx,18))], '--r','LineWidth',2)

% plotting minimum and maximum asymptotes
plot([log10(0.5*band_start) log10(1.5*band_end)],[params_and_features(idx,21)-params_and_features(idx,18) params_and_features(idx,21)-params_and_features(idx,18)],'--b','LineWidth',2)
plot([log10(0.5*band_start) log10(1.5*band_end)],[0 0],'--b','LineWidth',2)

% setting axis limits and labels
xlim([log10(0.5*band_start) log10(1.5*band_end)])
ylim([-0.1*(params_and_features(idx,21)-params_and_features(idx,18)) 1.1*(params_and_features(idx,21)-params_and_features(idx,18))])
xlabel('Log10 Dose (uM)','FontSize',title_sz)
ylabel('Calcium Response (uM)','FontSize',title_sz)

set(gca,'linewidth',2)

% setting tick labels
xt = get(gca, 'XTick');
set(gca, 'FontSize', tick_sz);
yt = get(gca, 'YTick');
set(gca, 'FontSize', tick_sz);

% adding title
title('Example Dose-Response','FontSize',title_sz);
%%
saveas(fig, 'fig_5.png')