%% Task 2 - Minimize the energy consumption
clear; clc;
                                        % Remember to run this in the
                                        % correct folder. Otherwise it will
                                        % not find InputDataProject2.mat
load('../InputDataProject2.mat')        % Nodes, Links, L, T1, T2
nNodes= size(Nodes,1);
nLinks= size(Links,1);
nT1= size(T1,1);                     % flows of Service 1
nT2= size(T2,1);                     % flows of Service 2
T= [T1; T2];                         
nFlows= nT1 + nT2;
lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));   % length of each link (Km)

% Availability of each link
MTTR= 12;
CC= 220;
MTBF= (CC*365*24)./L;
A= MTBF./(MTBF + MTTR);
A(isnan(A))= 1;

timeLimit= 60;  % seconds

% number of candidates
kValues= [6 12 20];

%% Candidate paths (by length)
% First 20 computed once and the first k are the same for k = 6 and 12
kMax= max(kValues);
allP= cell(2,nFlows);
for f= 1:nT1
    [paths,~]= kShortestPath(L,T(f,1),T(f,2),kMax);
    allP{1,f}= paths;
    allP{2,f}= [];
end
for f= nT1+1:nFlows
    [firstPaths,secondPaths,~]= kShortestPathPairs(L,T(f,1),T(f,2),kMax);
    allP{1,f}= firstPaths;           % service path
    allP{2,f}= secondPaths;          % backup path
    fprintf("Path pairs of flow %d computed\n", f-nT1);
end

%% 2.b - k = 6
R6= runCase(6,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);

%% 2.c - k = 12 and k = 20
R12= runCase(12,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);
R20= runCase(20,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);

% save results for Exercice 4
results= {R6, R12, R20};
save('Task2_resultados.mat','results');

%% 2.d - plots comparing the 3 values of k
energy= cellfun(@(r) r.energy, results);
invest= cellfun(@(r) r.invest, results);
worst= cellfun(@(r) r.worstLoad, results);
runs= cellfun(@(r) r.noCycles, results);
labels= compose('k = %d', kValues);

figure;
subplot(2,2,1); bar(energy); grid on; xticklabels(labels); ylabel('Energy consumption');
subplot(2,2,2); bar(invest); grid on; xticklabels(labels); ylabel('Investment cost');
subplot(2,2,3); bar(worst); grid on; xticklabels(labels); ylabel('Worst link load (Gbps)');
subplot(2,2,4); bar(runs); grid on; xticklabels(labels); ylabel('Hill Climbing runs');
sgtitle('Task 2 - Minimization of energy consumption');


%% runCase - Runs the algorithm for one value of k and prints the results requested in 2.b / 2.c
% Keeps the first k candidates of each flow, runs the algorithm and prints the results

% INPUT: ( k ; allP ; nNodes ; Links ; lenLinks ; L ; A ; T ; nT1 ; timeLimit )
% OUTPUT: ( R )

function R= runCase(k,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit)
    nFlows= size(T,1);

    % keeping the first k candidates of each flow
    sP= cell(2,nFlows);
    nSP= zeros(1,nFlows);
    for f= 1:nFlows
        nSP(f)= min(k, length(allP{1,f}));
        sP{1,f}= allP{1,f}(1:nSP(f));
        if f > nT1
            sP{2,f}= allP{2,f}(1:nSP(f));
        end
    end

    [bestSol,~,noCycles,bestTime]= MultiStartHC_Energy(nNodes,Links,lenLinks,T,sP,nSP,timeLimit);
    R= calcSolution(nNodes,Links,L,A,T,sP,bestSol,nT1);
    R.k= k;
    R.bestTime= bestTime;
    R.noCycles= noCycles;
    R.sol= bestSol;
    R.sP= sP;

    fprintf("\nk = %d\n", k);
    printSolution(R,Links);
    fprintf(" Running time of the best solution = %.2f s\n", bestTime);
    fprintf(" Number of Hill Climbing runs = %d\n", noCycles);
end

%% MultiStartHC_Energy - Multi Start Hill Climbing with Greedy Randomized initial solutions (minimizes the energy)
% Repeats Greedy Randomized + Hill Climbing until the time limit and keeps the best solution

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; nSP ; timeLimit )
% OUTPUT: ( bestSol ; bestObj ; noCycles ; bestTime )

function [bestSol,bestObj,noCycles,bestTime] = MultiStartHC_Energy(nNodes,Links,lenLinks,T,sP,nSP,timeLimit)

    t= tic;
    nFlows= size(T,1);
    bestObj= inf;
    bestSol= ones(1,nFlows);
    bestTime= 0;
    noCycles= 0;

    while toc(t) < timeLimit
        % initial Greedy Randomized solution
        [sol,obj]= GreedyRandomized(nNodes,Links,lenLinks,T,sP,nSP);
        % improvement with Hill Climbing (only if the initial solution is feasible)
        if obj < inf
            [sol,obj]= HillClimbing(nNodes,Links,lenLinks,T,sP,nSP,sol,obj,t,timeLimit);
        end
        noCycles= noCycles + 1;
        if obj < bestObj
            bestSol= sol;
            bestObj= obj;
            bestTime= toc(t);
        end
    end
end

%% GreedyRandomized - Builds an initial solution: random order of the flows, best candidate (energy) for each flow
% 1st alternative: random order of the flows; for each flow, the candidate with the lowest energy with the flows already routed

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; nSP )
% OUTPUT: ( sol ; obj )

function [sol,obj]= GreedyRandomized(nNodes,Links,lenLinks,T,sP,nSP)
    nFlows= size(T,1);
    sol= zeros(1,nFlows);
    for f= randperm(nFlows)
        bestP= randi(nSP(f));     % if no candidate is feasible, a random one is kept
        bestF= inf;
        for p= 1:nSP(f)
            sol(f)= p;
            v= solutionEnergy(nNodes,Links,lenLinks,T,sP,sol);
            if v < bestF
                bestF= v;
                bestP= p;
            end
        end
        sol(f)= bestP;
    end
    obj= solutionEnergy(nNodes,Links,lenLinks,T,sP,sol);
end

%% HillClimbing - Improves a solution by changing the candidate of one flow at a time (best neighbour)
% Best neighbour variant: neighbours = solutions that change the candidate of a single flow

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; nSP ; sol ; obj ; t ; timeLimit )
% OUTPUT: ( sol ; obj )

function [sol,obj]= HillClimbing(nNodes,Links,lenLinks,T,sP,nSP,sol,obj,t,timeLimit)
    nFlows= size(T,1);
    improved= true;
    while improved && toc(t) < timeLimit
        bestNeighObj= obj;
        bestNeigh= sol;
        for f= 1:nFlows
            for p= 1:nSP(f)
                if p ~= sol(f)
                    neigh= sol;
                    neigh(f)= p;
                    v= solutionEnergy(nNodes,Links,lenLinks,T,sP,neigh);
                    if v < bestNeighObj
                        bestNeighObj= v;
                        bestNeigh= neigh;
                    end
                end
            end
        end
        if bestNeighObj < obj
            sol= bestNeigh;
            obj= bestNeighObj;
        else
            improved= false;
        end
    end
end

%% solutionEnergy - Energy of a solution (infinite if any link needs more than 200 Gbps)
% Energy of the solution; infinite if any link needs more than 200 Gbps

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; sol )
% OUTPUT: ( v )

function v= solutionEnergy(nNodes,Links,lenLinks,T,sP,sol)
    [energy,~,feasible]= evalNetwork(nNodes,Links,lenLinks,T,sP,sol);
    if feasible
        v= energy;
    else
        v= inf;
    end
end

%% EvalNetwork - Calculates upgrades, investment, loads, and energy, using the professor's functions
% Evaluates the energy and the investment cost of a solution

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; sol )
% OUTPUT: ( energy ; invest ; feasible ; Cap ; Loads )

function [energy,invest,feasible,Cap,Loads] = evalNetwork(nNodes,Links,lenLinks,T,sP,sol)

    % required capacity with 1:1 protection (worst single link failure)
    Cap= calcLinkBand1to1(nNodes,Links,T,sP,sol);
    reqCap= max(Cap(:,3:4),[],2);              % highest of the 2 directions
    feasible= all(reqCap <= 200);
    upgraded= reqCap > 100;                    % links upgraded to 200 Gbps

    % investment cost: 500 + 0.5*length for each upgraded link
    invest= sum(500 + 0.5*lenLinks(upgraded));

    % loads without failures: Service 1 paths and Service 2 service paths
    Loads= calcLinkLoads(nNodes,Links,T,sP(1,:),sol);
    active= any(Loads(:,3:4) > 0, 2);          % links in operation (the others are in sleeping mode)

    % energy: 14+0.1*len (100 Gbps) or 20+0.2*len (200 Gbps) in operation; 4 in sleeping mode
    eOn= (14 + 0.1*lenLinks).*(~upgraded) + (20 + 0.2*lenLinks).*upgraded;
    energy= sum(eOn(active)) + 4*sum(~active);
end

%% CalcSolution - Combines everything and calculates the availability of each service
% Computes all the requested results of a solution

% INPUT: ( nNodes ; Links ; L ; A ; T ; sP ; sol ; nT1 )
% OUTPUT: ( R - structure with availabilities, capacities, investment, loads and energy )

function R = calcSolution(nNodes,Links,L,A,T,sP,sol,nT1)

    nFlows= size(T,1);
    lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));

    [R.energy,R.invest,R.feasible,R.Cap,R.Loads]= evalNetwork(nNodes,Links,lenLinks,T,sP,sol);
    R.reqCap= max(R.Cap(:,3:4),[],2);
    R.upgraded= find(R.reqCap > 100);
    R.sleeping= find(~any(R.Loads(:,3:4) > 0, 2));
    R.worstLoad= max(max(R.Loads(:,3:4)));
    R.avgLoad= mean(mean(R.Loads(:,3:4)));

    % availability of each flow
    % Service 1: product of the availabilities of the links of the path
    % Service 2: pair of disjoint paths -> 1 - (1-a1)*(1-a2)
    R.avail= zeros(1,nFlows);
    for f= 1:nFlows
        a1= pathAvail(A,sP{1,f}{sol(f)});
        if f <= nT1
            R.avail(f)= a1;
        else
            a2= pathAvail(A,sP{2,f}{sol(f)});
            R.avail(f)= 1 - (1-a1)*(1-a2);
        end
    end
    R.availS1= mean(R.avail(1:nT1));
    R.availS2= mean(R.avail(nT1+1:end));
end

%% pathAvail - Availability of a path (product of the links)
function a= pathAvail(A,path)
    a= prod(A(sub2ind(size(A),path(1:end-1),path(2:end))));
end

%% printSolution - Prints the requested results of a solution
% Prints the results of a solution (computed by calcSolution)

% INPUT: ( R ; Links )
% OUTPUT: ( - )

function printSolution(R,Links)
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
