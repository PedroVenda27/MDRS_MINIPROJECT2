%% Creates the figures of 2.d and 3.d for the report (REPORT_LATEX/figures)
% Uses the results saved by the scripts of Exercises 2 and 3 (Task2_resultados.mat, Task3_resultados.mat)
if ~exist([fileparts(mfilename('fullpath')) '/figures'],'dir'), mkdir([fileparts(mfilename('fullpath')) '/figures']); end
base= [fileparts(mfilename('fullpath')) '/../'];   % MINI-PROJECT 2 folder
tasks= {'2','EXERCICIO 2/Task2_resultados.mat','Task 2 - Minimization of energy consumption'; ...
        '3','EXERCICIO 3/Task3_resultados.mat','Task 3 - Minimization of investment cost'};
for i= 1:2
    S= load([base 'WORK/' tasks{i,2}]); results= S.results;
    kValues= cellfun(@(r) r.k, results);
    energy= cellfun(@(r) r.energy, results);
    invest= cellfun(@(r) r.invest, results);
    worst= cellfun(@(r) r.worstLoad, results);
    runs= cellfun(@(r) r.noCycles, results);
    labels= compose('k = %d', kValues);
    f= figure('Position',[100 100 900 700]);
    try, theme(f,'light'); catch, end      % white background even if MATLAB uses the dark theme
    subplot(2,2,1); bar(energy); grid on; xticklabels(labels); ylabel('Energy consumption');
    subplot(2,2,2); bar(invest); grid on; xticklabels(labels); ylabel('Investment cost');
    subplot(2,2,3); bar(worst); grid on; xticklabels(labels); ylabel('Worst link load (Gbps)');
    subplot(2,2,4); bar(runs); grid on; xticklabels(labels); ylabel('Hill Climbing runs');
    sgtitle(tasks{i,3});
    exportgraphics(f,[base 'REPORT_LATEX/figures/Task' tasks{i,1} 'd.png'],'Resolution',200,'BackgroundColor','white','Padding',20);
    close(f); disp(['ok ' tasks{i,1}]);
end
