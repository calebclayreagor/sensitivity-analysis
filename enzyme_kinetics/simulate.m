% simulation protocol
function [log] = simulate(simulation_time,row)
    % simulation
    [~, ~,species_out,~] = MM(simulation_time, [], row, 1);
    %%
    % columns = substrate conc., product conc. 
    log = [species_out(:,2),species_out(:,4)];
end