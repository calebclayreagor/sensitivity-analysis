%% Generate subspace: Behavior 2
clearvars;
%%
% loading parameter space:
% rows are parameter sets, columns are 17 parameters, 5 regression variables,
% start, end of bandwidth
params_and_features = csvread('parameter_space.csv');
maximum_responses = params_and_features(:,21)-params_and_features(:,18);
bandwidths = params_and_features(:,24)-params_and_features(:,23);
%% Cleaning data before passing to subspace selection algorithm
% NaN if EC50 <= EC10
ec50_ec10 = find(params_and_features(:,20) <= params_and_features(:,23));
maximum_responses(ec50_ec10) = NaN;
params_and_features(ec50_ec10,:) = NaN;
bandwidths(ec50_ec10,:) = NaN;
% NaN if EC90 <= EC50
ec90_ec50 = find(params_and_features(:,24) <= params_and_features(:,20));
maximum_responses(ec90_ec50) = NaN;
params_and_features(ec90_ec50,:) = NaN;
bandwidths(ec90_ec50,:) = NaN;
% NaN if dose-response slope is negative
neg_slope = find(params_and_features(:,19) < 0);
maximum_responses(neg_slope) = NaN;
params_and_features(neg_slope,:) = NaN;
bandwidths(neg_slope,:) = NaN;
% NaN if bandwidth = 0
zero_bandwidth = find(bandwidths == 0);
maximum_responses(zero_bandwidth,:) = NaN;
params_and_features(zero_bandwidth,:) = NaN;
bandwidths(zero_bandwidth) = NaN;
% NaN if max response = 0
max_min = find(maximum_responses == 0);
maximum_responses(max_min,:) = NaN;
params_and_features(max_min,:) = NaN;
bandwidths(max_min) = NaN;
% log transforming parameters and behavior
log_max_responses = log10(maximum_responses);
log_parameters = log10(params_and_features(:,1:17));
regression_vars = params_and_features(:,18:22);
log_bandwidths = log10(bandwidths);
%% 
% compiling subspace
% results: rows are parameter sets, columns are 17 log parameters, 17
% components, 5 regression variables, log bandwidths, log max responses
[results,coeff,sensitivities] = subspace_selection(log_max_responses,log_parameters,[regression_vars,log_bandwidths],100);
%%
% computing sensitivities to individual parameters
parameter_behavior_correlation = corrcoef([results(:,1:17) results(:,end)]);
parameter_sensitivities = abs(parameter_behavior_correlation(1:end-1,end));
%%
% computing sensitivities for other behaviors: bandwidth, ec50
component_bandwidth_correlation = corrcoef([results(:,18:34) results(:,end-1)],'Rows','complete');
bandwidth_sensitivities = abs(component_bandwidth_correlation(1:end-1,end));
component_ec50_correlation = corrcoef([results(:,18:34) log10(results(:,37))]);
ec50_sensitivities = abs(component_ec50_correlation(1:end-1,end));
%%
% writing output with LCSA results
csvwrite('sensitivities_behavior_2.csv',sensitivities);
csvwrite('component_loadings_behavior_2.csv',coeff);
csvwrite('parameter_sensitivities_behavior_2.csv',parameter_sensitivities);
csvwrite('ec50_sensitivities_behavior_2.csv',ec50_sensitivities);
csvwrite('bandwidth_sensitivities_behavior_2.csv',bandwidth_sensitivities);
%%
% writing output with subspace
csvwrite('subspace_behavior_2.csv',results);
n = length(results(:,1))