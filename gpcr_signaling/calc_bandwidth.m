% calculating the response bandwidth given a dose-response curve
function [bandwidth_locs] = calc_bandwidth(vars)
    if length(vars) ~= 5
        vars = vars(18:22);
    end
    %%
    % declare symbolic function for dose-response curve
    syms f(x)
    f(x) = vars(4)+(vars(1)-vars(4))/((1+(x/vars(3))^vars(2))^vars(5));
    %%
    % find start of bandwidth
    start_range = f(x) == 0.1*(vars(4)-vars(1))+vars(1); % EC10 response
    ec10 = vpasolve(start_range,x,[0,100]); % EC10
    %%
    % find end of bandwidth
    end_range = f(x) == 0.9*(vars(4)-vars(1))+vars(1); % EC90 response
    ec90 = vpasolve(end_range,x,[0,100]); % EC90
    %%
    % return results
    if isempty(ec10) == 0 && isempty(ec90) == 0
        bandwidth_locs = [ec10, ec90];
    else
        bandwidth_locs = [NaN, NaN];
    end
end