clear all
close all
clc

% Reading from MATLAB .mat file all input matrices and
% determining the no. of nodes, no. of links and no. of flows:
load('InputData.mat')
nNodes= size(Nodes,1);
nLinks= size(Links,1);
nFlows= size(T,1);

% Plotting the network topology in figure 10:
plotGraph(Nodes,Links,10);

%% Dealing with shortest paths

% Computing up to k=10 shortest paths for flow f=4:
k= 10;
f= 4;
[shortestPath, totalCost] = kShortestPath(L,T(f,1),T(f,2),k);

% and visualizing the 6th path and its length:
i= 6;
fprintf('Path %d:  %s  (length= %.1f)\n',i,num2str(shortestPath{i}),totalCost(i));

% Computing up to k=6 shortest paths for all flows from 1 to nFlows:
k= 6;
sP= cell(1,nFlows);
nSP= zeros(1,nFlows);
% sP{f}{i} is the i-th path of flow f
% nSP(f) is the number of paths of flow f
for f=1:nFlows
    [shortestPath, totalCost] = kShortestPath(L,T(f,1),T(f,2),k);
    sP{f}= shortestPath;
    nSP(f)= length(totalCost);
end

% and visualizing all paths of flow 2:
f= 2;
fprintf('\nFlow %d:\n',f);
for i= 1:nSP(f)
    fprintf('\tPath %d:  %s\n',i,num2str(sP{f}{i}));
end

% Computing the link loads using the first (shortest) path of each flow:
sol= ones(1,nFlows);
Loads= calcLinkLoads(nNodes,Links,T,sP,sol);
% Determine the worst link load of the solution:
maxLoad= max(max(Loads(:,3:4)));
% Determine the average link load of the solution:
avgLoad= mean(mean(Loads(:,3:4)));
fprintf('\n');
fprintf('Worst link load = %.2f Gbps\n',maxLoad);
fprintf('Avg. link load  = %.2f Gbps\n',avgLoad);


%% OPTIMIZATION ALGORITHM:
%   - based on random strategy
%   - with all candidate routing paths
%   - with time limit of 10 seconds
k= inf;
sP= cell(1,nFlows);
nSP= zeros(1,nFlows);
for f=1:nFlows
    [shortestPath, totalCost] = kShortestPath(L,T(f,1),T(f,2),k);
    sP{f}= shortestPath;
    nSP(f)= length(totalCost);
end
timeLimit= 10;
[bestSol,noCycles,avObjective,bestTime] = RandomAlg(nNodes,Links,T,sP,nSP,timeLimit);

%Output of routing solution:
fprintf('\nRouting paths of the solution:\n')
for f= 1:nFlows
    selectedPath= bestSol(f);
    fprintf('Flow %2d - Path %2d:  %s\n',f,selectedPath,num2str(sP{f}{selectedPath}));
end

bestLoads= calcLinkLoads(nNodes,Links,T,sP,bestSol);
bestLoad= max(max(bestLoads(:,3:4)));
avgLoad= mean(mean(bestLoads(:,3:4)));
%Output of link loads of the routing solution:
fprintf('Worst link load of the best solution = %.2f\n',bestLoad);
fprintf('Average link load of the best solution = %.2f\n',avgLoad);
%Output of the algorithm performace values:
fprintf('Number of algorithm iterations = %d\n',noCycles);
fprintf('Avg. worst link load among all solutions = %.2f\n',avObjective);
fprintf('Running time of the best solution = %.2f sec\n',bestTime);


%% Dealing with pairs of disjoint paths

% Computing up to k=6 pairs of link disjoint paths
% for all flows from 1 to nFlows:
k= 6;
sP= cell(2,nFlows);
nSP= zeros(1,nFlows);
% sP{1,f}{i} is the 1st path of the i-th path pair of flow f
% sP{2,f}{i} is the 2nd path of the i-th path pair of flow f
% nSP(f) is the number of path pairs of flow f
for f=1:nFlows
    [firstPaths,secondPaths,pairCosts] = kShortestPathPairs(L,T(f,1),T(f,2),k);
    sP{1,f}= firstPaths;
    sP{2,f}= secondPaths;
    nSP(f)= length(pairCosts);
end

% and visualizing all path pairs of flow 2:
f= 2;
fprintf('\n');
fprintf('Flow %d:\n',f);
for i= 1:nSP(f)
    fprintf('  Path pair %d: ',i);
    fprintf(' Path 1:  %s\n',num2str(sP{1,f}{i}));
    fprintf('\t\t\t\tPath 2:  %s\n',num2str(sP{2,f}{i}));
end

% Computing the bandwidth capacity required on each link using the
% first path pair of each flow with 1+1 protection:
sol= ones(1,nFlows);
Loads= calcLinkBand1plus1(nNodes,Links,T,sP,sol);
% Determine the worst bandwidth required among all links:
maxLoad= max(max(Loads(:,3:4)));
% Determine the total bandwidth required in all links:
totalBand= sum(sum(Loads(:,3:4)));
fprintf('Protection 1+1:\n');
fprintf('   Worst required bandwidth = %.2f\n',maxLoad);
fprintf('   Total required bandwidth = %.2f\n',totalBand);

% Computing the bandwidth capacity required on each link using the
% first path pair of each flow with 1:1 protection:
sol= ones(1,nFlows);
Loads= calcLinkBand1to1(nNodes,Links,T,sP,sol);
% Determine the worst bandwidth required among all links:
maxLoad= max(max(Loads(:,3:4)));
% Determine the total bandwidth required in all links:
totalBand= sum(sum(Loads(:,3:4)));
fprintf('Protection 1:1:\n');
fprintf('   Worst required bandwidth = %.2f\n',maxLoad);
fprintf('   Total required bandwidth = %.2f\n',totalBand);

