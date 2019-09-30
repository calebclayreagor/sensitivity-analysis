% function chooses subspace to maximize the correlation between the last 
% component value and behavior by performing pca using a sliding window 
% at some discrete number of intervals
function [output,coeff,sensitivities] = subspace_selection(behavior,parameters,misc,intervals)
    %% removing outliers
    outliers = isoutlier(behavior);
    behavior(outliers == 1) = NaN;
    parameters(outliers == 1) = NaN;
    if length(misc) >= 1
        misc(outliers == 1) = NaN;
    end
    breaks = linspace(min(behavior),max(behavior),intervals)';
    %% testing every subspace: breaks(j) < subspace < breaks(k)
    % preallocating results
    results_accu = 0;
    for j = 1:intervals
        for k = 1:intervals
            if breaks(j) < breaks(k)
                results_accu = results_accu + 1;
            end
        end
    end
    %%
    results = zeros(results_accu,3); % [breaks(j), breaks(k), R]
    for j = 1:intervals
        for k = 1:intervals
            if breaks(j) < breaks(k)
                % preallocating subspace
                subspace_accu = 0;
                for i = 1:length(behavior)
                    if (behavior(i) > breaks(j)) && (behavior(i) < breaks(k))
                         subspace_accu = subspace_accu + 1;  
                    end
                end
                %%
                % compiling subspace (ignoring misc)
                subspace = zeros(subspace_accu,length(parameters(1,:)));
                behavior_subspace = zeros(subspace_accu,1);
                skipped_sets = 0;
                for i = 1:length(behavior)
                    if (behavior(i) > breaks(j)) && (behavior(i) < breaks(k))
                        subspace(i-skipped_sets,:) = parameters(i,:);
                        behavior_subspace(i-skipped_sets,:) = behavior(i,:);
                    else
                        skipped_sets = skipped_sets + 1;
                    end
                end
                %%
                % normalizing parameters in subspace before SVD
                z_scored_params = zscore(subspace);
                %%
                % SVD of z-scored parameters in subspace
                [~,score,~,~,~,~] = pca(z_scored_params);
                %%
                % updating results
                [row,~] = find(results==0,1);
                %%
                if length(subspace(:,1)) > 1000
                    % correlate last component value and behavior
                    R = corrcoef([score(:,end),behavior_subspace]);
                    results(row,:) = [breaks(j),breaks(k),R(1,2)];
                else
                    results(row,:) = [NaN, NaN, NaN];
                end
                Progress = row/results_accu
            end
        end
    end
    %% performing SVD on final, maximized subspace
    [~,I] = max(abs(results),[],1);
    wind_start = results(I(3),1)
    wind_end = results(I(3),2)
    R = results(I(3),3)
    %%
    % preallocating subspace
    subspace_accu = 0;
    for i = 1:length(behavior)
        if (behavior(i) > wind_start) && (behavior(i) < wind_end)
             subspace_accu = subspace_accu + 1;  
        end
    end
    %%
    % compiling subspace (including misc)
    subspace = zeros(subspace_accu,length(parameters(1,:)));
    behavior_subspace = zeros(subspace_accu,1);
    if length(misc) >= 1
        misc_subspace = zeros(subspace_accu,length(misc(1,:)));
    else
        misc_subspace = [];
    end
    skipped_sets = 0;
    for i = 1:length(behavior)
        if (behavior(i) > wind_start) && (behavior(i) < wind_end)
            subspace(i-skipped_sets,:) = parameters(i,:);
            behavior_subspace(i-skipped_sets,:) = behavior(i,:);
            if length(misc) >= 1
                misc_subspace(i-skipped_sets,:) = misc(i,:);
            end
        else
            skipped_sets = skipped_sets + 1;
        end
    end
    %%
    % normalizing parameters in subspace before SVD
    z_scored_params = zscore(subspace);
    %%
    % SVD of z-scored parameters in subspace
    [coeff,score,~,~,~,~] = pca(z_scored_params);
    %%
    output = [subspace,score,misc_subspace,behavior_subspace];
    %%
    % computing sensitivity indices
    component_behavior_correlation = corrcoef([score behavior_subspace]);
    sensitivities = abs(component_behavior_correlation(1:end-1,end));
    
end