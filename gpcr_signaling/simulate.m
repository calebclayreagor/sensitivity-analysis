% simulation protocol
function [calcium_log] = simulate(pulses,equil_time,pulse_time,wash_time,row)
    % pre-allocating species log
    species_log = zeros(120001,5);
    %%
    % equilibration
    [~, ~,species_out,~] = Yao_model(equil_time, [], row, 1);
    species_log(1,:) = species_out(end,:);
    %%
    % 10s pulse of ligand, 110s buffer wash
    % resets to equilibrium conditions between doses
    for k = 1:length(pulses(:,1))
        pulse = pulses(k,1);
        [~, ~,species_out,~] = Yao_model(pulse_time, [pulse, species_log(1,2:5)], row, 1);
        species_log(2+(120*(k-1)):11+(120*(k-1)),:) = species_out;
        [~, ~,species_out,~] = Yao_model(wash_time, [0, species_log(11+(120*(k-1)),2:5)], row, 1);
        species_log(12+(120*(k-1)):121+(120*(k-1)),:) = species_out;
    end
    %%
    % compiling calcium log
    calcium_log = species_log(:,5); 
    calcium_log = calcium_log.'; % calcium timecourse
end