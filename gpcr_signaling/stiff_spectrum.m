% function finds stiff spectrum by decomposing regions using pca over a  
% sliding window of sub-samples given window size and number of sub-samples
function [spectrum,projection,limits] = stiff_spectrum(behavior,parameters,sub_samples,window,stiff_mode,lower_lim,upper_lim)
    num_parameters = length(parameters(1,:));
    %% removing outliers
    outliers = isoutlier(behavior);
    behavior(outliers == 1) = NaN;
    parameters(outliers == 1) = NaN;
    num_breaks = sub_samples + 1;
    breaks = linspace(min(behavior),max(behavior),num_breaks)';
    %% decomposing regions
    num_regions = sub_samples - window + 1;
    spectrum = zeros(num_regions,num_parameters);
    projection = zeros(num_regions,1);
    limits = zeros(1,2);
    for i = 1:num_regions
        %% preallocating region
        region_accu = 0;
        for j = 1:length(behavior)
            if (behavior(j) > breaks(i)) && (behavior(j) < breaks(i+window))
                region_accu = region_accu + 1;  
            end
        end
        %% setting subspace limits if in bin
        if (lower_lim > breaks(i)) && (lower_lim < breaks(i+window))
            limits(1) = i;
        elseif (upper_lim > breaks(i)) && (upper_lim < breaks(i+window))
            limits(2) = i;
        end 
        %% compiling region
        region = zeros(region_accu,num_parameters);
        behavior_region = zeros(region_accu,1);
        skipped_sets = 0;
        for j = 1:length(behavior)
            if (behavior(j) > breaks(i)) && (behavior(j) < breaks(i+window))
                region(j-skipped_sets,:) = parameters(j,:);
                behavior_region(j-skipped_sets,:) = behavior(j,:);
            else
                skipped_sets = skipped_sets + 1;
            end
        end
        %% normalizing parameters in region before SVD
        z_scored_params = zscore(region);
        %% SVD of z-scored parameters in region
        [coeff,~] = pca(z_scored_params);
        %% updating spectrum, projection and labels
        spectrum(i,:) = coeff(:,end)';
        projection(i) = mean(stiff_mode.^2*region');
    end
    %% normalize projection between 0 and 1 for visualization
    projection = (projection - min(projection))/(max(projection)-min(projection));
end