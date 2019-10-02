%% Generate parameter space
clearvars;
%%
mex Yao_model_cvode.c -I/usr/local/include -L/usr/local/include -lsundials_nvecserial -lsundials_cvode -lm
%%
% creating Latin hypercube sampled parameter matrix: rows are parameter sets, 
% columns are the 17 parameters (n=10^5); sampling log10 fold changes
params_fc = lhsu(-1*ones(1,17),ones(1,17),100000);
%%
% center of fold changes, from Yao et al
ref_vals = [1,0.0083,1.25,1,0.5,1.25,1,0.4,0.13,0.0823,150,10,0.4,575,5.2,45,2];
%%
% translating log10 fold change values to real values
params = zeros(length(params_fc(:,1)),17);
for i = 1:17
    params(:,i) = 10.^(params_fc(:,i)+log10(ref_vals(i)));
end
%%
% adding 18th parameter as 0 for reverse calcium ODE rate
params = [params,zeros(length(params(:,1)),1)];
%%
bad_fit = 0; % accumulator for # of parameter sets with a bad regression fit
%%
pulses = linspace(0.05,50,1000); % ligand pulse concentrations
pulses = pulses';
%%
% creating reference vector for later use in constructing dose-response
% curves; basically, each dose is repeated 120 times in vector to 
% correspond to the 120 seconds of that dose's simulation time
pulse_doses = zeros(1,1+length(pulses(:,1))*120);
for i = 1:length(pulses(:,1))
    pulse_doses(2+120*(i-1):121+120*(i-1)) = pulses(i,1);
end
%%
equil_time = 0:5000;
equil_time = equil_time(:); % equilibration timepoints
pulse_time = 1:10;
pulse_time = pulse_time(:); % ligand pulse timepoints
wash_time = 1:110;
wash_time = wash_time(:); % buffer wash timepoints
%%
% will hold dose-response logistic regression variables
dose_response_vars = zeros(length(params(:,1)),5);
%%
% constructing dose-response curves for parameter space;
% looping through all latin hypercube sampled parameter sets 
for j = 1:length(params(:,1))
    % selecting parameter set
    row = params(j,:);
    %%
    % simulating calcium responses to pulses
    calcium_log = simulate(pulses,equil_time,pulse_time,wash_time,row);
    %%
    % extracting peak calcium responses from each ligand pulse
    % peaks = y vals for dose-response points
    [peaks,locations] = findpeaks(calcium_log,'MinPeakProminence',.001);
    %%
    doses = zeros(1,length(locations(1,:))); % x vals for dose-response points
    for i = 1:length(locations(:))
        doses(i) = pulse_doses(locations(i));
    end
    %%
    % fitting five variable logistic regression to dose-response curve
    if length(doses) > 10
        [vars,gf] = L5P(doses',peaks');
    else
        gf.adjrsquare = 0;
    end
    %%
    % adding regression results to dose_response_vars matrix
    if gf.adjrsquare >= 0.95 % if curve has good fit to points
        dose_response_vars(j,:) = [vars.A vars.B vars.C vars.D vars.E];
    else
        dose_response_vars(j,:) = [NaN NaN NaN NaN NaN];
        bad_fit = bad_fit + 1;
    end
    %%
    % printing running log
    text = 'Step 1/2 Progress'
    j/length(params(:,1))
end
%%
% adding parameters, regression variables into all_params
% rows are parameter sets, columns are 17 parameters, 5 regression variables
all_params = zeros(length(params(:,1))-bad_fit,22);
skips = 0; % keeps track of how many bad_fits have been skipped at any given time in loop
for i = 1:length(params(:,1))
    if isnan(dose_response_vars(i,1))
        skips = skips + 1;
        continue
    else
        all_params(i-skips,:) = [params(i,1:end-1), dose_response_vars(i,:)];
    end
end
%%
% determining start and end of response bandwidth: EC10,EC90
bandwidth_locs = zeros(length(all_params(:,1)),2); % start, end of bandwidth
for i = 1:length(all_params(:,1))
    bandwidth_locs(i,:) = calc_bandwidth(all_params(i,:));
    %%
    % printing running log
    text = 'Step 2/2 Progress'
    i/length(all_params(:,1))
end
%%
% adding all_params, bandwidth start, end into params_and_features
% rows are parameter sets, columns are 17 parameters, 5 regression variables, 
% start, end of bandwidth
params_and_features = zeros(length(all_params(:,1)),24);
for i = 1:length(all_params(:,1))
    params_and_features(i,:) = [all_params(i,:), bandwidth_locs(i,:)];
end
%%
% writing output files
csvwrite('parameter_space.csv',params_and_features);