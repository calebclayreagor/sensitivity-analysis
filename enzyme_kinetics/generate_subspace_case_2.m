%% Generate subspace for enzyme kinetics (case 2)
clearvars;
%%
% loading parameter space: rows are parameter sets, 
% columns are kp1 (kf in 1/uM*s), km1 (kr in 1/s), k2 (kcat in 1/s), E0 (in
% uM), S0 (in uM), and V (in uM/s)
params_and_features = csvread('parameter_space.csv');
%% Initial filtering before passing to subspace selection algorithm
% NaN if S0 < 1000*KM (where KM = (kcat + kr)/kf)
initial_conditions = find(params_and_features(:,5) < 1000*(params_and_features(:,3)+params_and_features(:,2))./params_and_features(:,1));
params_and_features(initial_conditions,:) = NaN;
% log transforming parameters and behavior
log_parameters = log10(params_and_features(:,1:5));
log_behavior = log10(params_and_features(:,6));
%% 
% compiling subspace
% results: rows are parameter sets, columns are 5 log parameters, 5
% components, log d[P]/dt
[results,coeff,sensitivities] = subspace_selection(log_behavior,log_parameters,[],50);
%%
% computing sensitivities to individual parameters
parameter_behavior_correlation = corrcoef([results(:,1:5) results(:,11)]);
parameter_sensitivities = abs(parameter_behavior_correlation(1:end-1,end));
%%
% writing output with LCSA results
csvwrite('sensitivities_case_2.csv',sensitivities);
csvwrite('component_loadings_case_2.csv',coeff);
csvwrite('parameter_sensitivities_case_2.csv',parameter_sensitivities)
%%
% writing output with subspace
csvwrite('subspace_case_2.csv',results);
n = length(results(:,1))
of = sum(~isnan(log_behavior))