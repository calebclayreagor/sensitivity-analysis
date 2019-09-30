%% Generate parameter space for enzyme kinetics model
clearvars;
%%
mex MM_cvode.c -I/usr/local/include -L/usr/local/include -lsundials_nvecserial -lsundials_cvode -lm
%%
% creating latin hypercube sampled parameter matrix: rows are parameter sets, 
% columns are kp1 (kf in 1/uM*s), km1 (kr in 1/s), k2 (kcat in 1/s), E0 (in uM)
% and S0 (in uM) (n=10^5); sampling log10 fold changes
params_fc = lhsu(-2*ones(1,5),2*ones(1,5),100000);
%%
% center of fold changes
ref_vals = [1,0.1,0.01,0.01,1];
%%
% translating log10 fold change values to real values
params = zeros(length(params_fc(:,1)),5);
for i = 1:5
    params(:,i) = 10.^(params_fc(:,i)+log10(ref_vals(i)));
end
%%
simulation_time = 1:10;
simulation_time = simulation_time(:); % simulation timepoints
%%
% will hold parameters and response features: kp1, km1, k2, E0, S0, and V
params_and_features = zeros(length(params(:,1)),6);
%%
% looping through all latin hypercube sampled parameter sets 
for j = 1:length(params(:,1))
    % selecting parameter set
    row = params(j,:);
    %%
    % simulating phosphorylation kinetics using MM model
    log = simulate(simulation_time,row);
    %%
    % updating results
    params_and_features(j,:) = [row,mean(diff(log(:,2)))];
    %%
    % printing running log
    Progress = j/length(params(:,1))
end
%%
% writing output files
csvwrite('parameter_space.csv',params_and_features); 