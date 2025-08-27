function covid_simulation

% ----------------------------
% Helper function: Binomial Sample
% ----------------------------
function result = binomial_sample(n, p)
    % Approximate binomial draw using random numbers
    result = sum(rand(1, n) < p);
end

% ----------------------------
% Stochastic SIR Model Simulation using Monte Carlo Method
% ----------------------------

% Initialization
N = 1000;           
I0 = 1;             
R0 = 0;             
S0 = N - I0 - R0;   

% Parameters
beta = 0.3;         
gamma = 0.1;        

% Simulation Settings
days = 100;         
simulations = 100;  

% Storage
S_results = zeros(simulations, days);
I_results = zeros(simulations, days);
R_results = zeros(simulations, days);

% ----------------------------
% Monte Carlo Simulation
% ----------------------------
for sim = 1:simulations
    S = S0;
    I = I0;
    R = R0;

    S_values = zeros(1, days);
    I_values = zeros(1, days);
    R_values = zeros(1, days);

    for day = 1:days
        prob_infection = 1 - exp(-beta * I / N);
        new_infected = binomial_sample(S, prob_infection);
        new_recovered = binomial_sample(I, gamma);

        S = S - new_infected;
        I = I + new_infected - new_recovered;
        R = R + new_recovered;

        S_values(day) = S;
        I_values(day) = I;
        R_values(day) = R;
    end

    S_results(sim, :) = S_values;
    I_results(sim, :) = I_values;
    R_results(sim, :) = R_values;
end

% ----------------------------
% Plotting Results
% ----------------------------
avg_S = mean(S_results, 1);
avg_I = mean(I_results, 1);
avg_R = mean(R_results, 1);

figure;
plot(1:days, avg_S, 'b', 'LineWidth', 2); hold on;
plot(1:days, avg_I, 'r', 'LineWidth', 2);
plot(1:days, avg_R, 'g', 'LineWidth', 2);

legend('Susceptible', 'Infected', 'Recovered');
xlabel('Days');
ylabel('Number of Individuals');
title('Stochastic SIR Model Simulation of COVID-19 Spread');
grid on;

end
