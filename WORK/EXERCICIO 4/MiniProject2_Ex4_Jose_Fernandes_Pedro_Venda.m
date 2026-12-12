%% Task 4 - Comparison of the solutions of Tasks 1, 2 and 3
% The scripts of Tasks 1, 2 and 3 must be run first (they save their results in .mat files)
clear; clc;

load('../InputDataProject2.mat')        % Nodes, Links, L, T1, T2

S1= load('../EXERCICIO 1/Task1_resultados.mat');
S2= load('../EXERCICIO 2/Task2_resultados.mat');
S3= load('../EXERCICIO 3/Task3_resultados.mat');

% Task 1: maximum availability solution
R1= S1.R;

% Task 2: best solution = lowest energy among k = 6, 12 and 20
energy= cellfun(@(r) r.energy, S2.results);
[~,i2]= min(energy);
R2= S2.results{i2};

% Task 3: best solution = lowest investment (tie: lowest energy)
invest= cellfun(@(r) r.invest, S3.results);
energy3= cellfun(@(r) r.energy, S3.results);
cand= find(invest == min(invest));
[~,j]= min(energy3(cand));
i3= cand(j);
R3= S3.results{i3};

sols= {R1, R2, R3};
names= ["Task 1 (max. availability)", sprintf("Task 2 (min. energy, k=%d)", R2.k), sprintf("Task 3 (min. investment, k=%d)", R3.k)];


%% Comparison table
fprintf("%-34s %12s %12s %10s %8s %10s %10s %9s %9s\n", "Solution", "Avail. S1", "Avail. S2", ...
    "Invest.", "Upgr.", "Energy", "Sleeping", "Worst", "Avg.");
for s= 1:3
    R= sols{s};
    fprintf("%-34s %12.7f %12.7f %10.1f %8d %10.1f %10d %9.2f %9.2f\n", names(s), R.availS1, R.availS2, ...
        R.invest, numel(R.upgraded), R.energy, numel(R.sleeping), R.worstLoad, R.avgLoad);
end

for s= 1:3
    fprintf("\n%s\n", names(s));
    printSolution(sols{s},Links);
end


%% Plots
availS1= cellfun(@(r) r.availS1, sols);
availS2= cellfun(@(r) r.availS2, sols);
inv= cellfun(@(r) r.invest, sols);
en= cellfun(@(r) r.energy, sols);
labels= ["Task 1" "Task 2" "Task 3"];

figure;
subplot(2,2,1); bar(availS1); grid on; xticklabels(labels); ylabel('Avg. availability S1');
ylim([min(availS1)-0.0005 1]);
subplot(2,2,2); bar(availS2); grid on; xticklabels(labels); ylabel('Avg. availability S2');
ylim([min(availS2)-0.000005 1]);
subplot(2,2,3); bar(inv); grid on; xticklabels(labels); ylabel('Investment cost');
subplot(2,2,4); bar(en); grid on; xticklabels(labels); ylabel('Energy consumption');
sgtitle('Task 4 - Availability vs energy vs investment');


%% ============================================================
% FUNCTIONS
% Our functions:          printSolution
% Professor's functions:  -
% ============================================================

%% OUR FUNCTIONS - Solution evaluation

% >>> OUR FUNCTION
function printSolution(R,Links)
% Prints the results of a solution (computed by calcSolution)
    fprintf(' Avg. availability Service 1 = %.7f\n', R.availS1);
    fprintf(' Avg. availability Service 2 = %.7f\n', R.availS2);
    fprintf(' Upgraded links (%d):', numel(R.upgraded));
    fprintf(' {%d-%d}', Links(R.upgraded,:)');
    fprintf('\n Investment cost = %.1f\n', R.invest);
    fprintf(' Worst link load = %.2f Gbps\n', R.worstLoad);
    fprintf(' Avg. link load  = %.2f Gbps\n', R.avgLoad);
    fprintf(' Energy consumption = %.1f\n', R.energy);
    fprintf(' Links in sleeping mode (%d):', numel(R.sleeping));
    fprintf(' {%d-%d}', Links(R.sleeping,:)');
    fprintf('\n');
    if ~R.feasible
        fprintf(' WARNING: infeasible solution (some links need more than 200 Gbps)\n');
    end
end
