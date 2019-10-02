%% Generate subspace: Behavior 1
clearvars;
%%
% loading parameter space:
% rows are parameter sets, columns are 17 parameters, 5 regression variables, 
% start, end of bandwidth
params_and_features = csvread('parameter_space.csv');
bandwidths = params_and_features(:,24)-params_and_features(:,23);
maximum_responses = params_and_features(:,21)-params_and_features(:,18);
%% Cleaning data before passing to subspace selection algorithm
% NaN if EC50 <= EC10
ec50_ec10 = find(params_and_features(:,20) <= params_and_features(:,23));
bandwidths(ec50_ec10) = NaN;
params_and_features(ec50_ec10,:) = NaN;
maximum_responses(ec50_ec10,:) = NaN;
% NaN if EC90 <= EC50
ec90_ec50 = find(params_and_features(:,24) <= params_and_features(:,20));
bandwidths(ec90_ec50) = NaN;
params_and_features(ec90_ec50,:) = NaN;
maximum_responses(ec90_ec50,:) = NaN;
% NaN if dose-response slope is negative
neg_slope = find(params_and_features(:,19) < 0);
bandwidths(neg_slope) = NaN;
params_and_features(neg_slope,:) = NaN;
maximum_responses(neg_slope,:) = NaN;
% NaN if bandwidth = 0
zero_bandwidth = find(bandwidths == 0);
bandwidths(zero_bandwidth) = NaN;
params_and_features(zero_bandwidth,:) = NaN;
maximum_responses(zero_bandwidth,:) = NaN;
% NaN if max response = 0
max_min = find(maximum_responses == 0);
bandwidths(max_min) = NaN;
params_and_features(max_min,:) = NaN;
maximum_responses(max_min,:) = NaN;
% log transforming parameters and behaviors
log_bandwidths = log10(bandwidths);
log_parameters = log10(params_and_features(:,1:17));
regression_vars = params_and_features(:,18:22);
log_maximum_responses = log10(maximum_responses);
%% 
% compiling subspace
% results: rows are parameter sets, columns are 17 log parameters, 17
% components, 5 regression variables, log max responses, log bandwidth
[results,coeff,sensitivities] = subspace_selection(log_bandwidths,log_parameters,[regression_vars,log_maximum_responses],100);
%%
% computing sensitivities to individual parameters
parameter_behavior_correlation = corrcoef([results(:,1:17) results(:,end)]);
parameter_sensitivities = abs(parameter_behavior_correlation(1:end-1,end));
%%
% computing sensitivities for other behaviors: ec50, maximum response
component_ec50_correlation = corrcoef([results(:,18:34) log10(results(:,37))]);
ec50_sensitivities = abs(component_ec50_correlation(1:end-1,end));
component_maxresponse_correlation = corrcoef([results(:,18:34) results(:,end-1)]);
maxresponse_sensitivities = abs(component_maxresponse_correlation(1:end-1,end));
%%
% writing output with LCSA results
csvwrite('sensitivities_behavior_1.csv',sensitivities);
csvwrite('component_loadings_behavior_1.csv',coeff);
csvwrite('parameter_sensitivities_behavior_1.csv',parameter_sensitivities);
csvwrite('ec50_sensitivities_behavior_1.csv',ec50_sensitivities);
csvwrite('maxresponse_sensitivities_behavior_1.csv',maxresponse_sensitivities);
%%
% writing output with subspace
csvwrite('subspace_behavior_1.csv',results);
n = length(results(:,1))