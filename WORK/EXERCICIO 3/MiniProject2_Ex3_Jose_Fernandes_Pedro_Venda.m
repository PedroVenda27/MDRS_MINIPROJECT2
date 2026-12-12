%% Task 3 - Minimize the investment cost (Multi Start Hill Climbing)
clear; clc;

load('../InputDataProject2.mat')        % Nodes, Links, L, T1, T2
nNodes= size(Nodes,1);
nLinks= size(Links,1);
nT1= size(T1,1);                     % flows of Service 1
nT2= size(T2,1);                     % flows of Service 2
T= [T1; T2];                         % both services together (Service 1 flows first)
nFlows= nT1 + nT2;
lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));   % length of each link (Km)

% availability of each link (Vasseur model, MTTR = 12 h, CC = 220 Km)
MTTR= 12;
CC= 220;
MTBF= (CC*365*24)./L;
A= MTBF./(MTBF + MTTR);
A(isnan(A))= 1;

timeLimit= 60;                       % seconds
kValues= [6 12 20];                  % number of candidates (3.b: 6 | 3.c: 12 and 20)

%% Candidate paths (by length)
% the first 20 are computed once; the first k are the same for k = 6 and 12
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

%% 3.b - k = 6 candidate paths (Service 1) and pairs of paths (Service 2)
R6= runCase(6,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);

%% 3.c - k = 12 and k = 20
R12= runCase(12,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);
R20= runCase(20,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit);

% save for Task 4
results= {R6, R12, R20};
save('Task3_resultados.mat','results');

%% 3.d - plots comparing the 3 values of k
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
sgtitle('Task 3 - Minimization of investment cost');

%% ============================================================
% FUNCTIONS
% Our functions:          runCase, MultiStartHC_Invest, GreedyRandomized, HillClimbing, Objective, evalNetwork, calcSolution, pathAvail, printSolution
% Professor's functions:  calcLinkBand1to1, calcLinkLoads, kShortestPath, kShortestPathPairs, dijkstra
% ============================================================

%% runCase - Runs the algorithm for one value of k and prints the results requested in 3.b / 3.c
function R= runCase(k,allP,nNodes,Links,lenLinks,L,A,T,nT1,timeLimit)
    nFlows= size(T,1);

    % keep only the first k candidates of each flow
    sP= cell(2,nFlows);
    nSP= zeros(1,nFlows);
    for f= 1:nFlows
        nSP(f)= min(k, length(allP{1,f}));
        sP{1,f}= allP{1,f}(1:nSP(f));
        if f > nT1
            sP{2,f}= allP{2,f}(1:nSP(f));
        end
    end

    [bestSol,~,noCycles,bestTime]= MultiStartHC_Invest(nNodes,Links,lenLinks,T,sP,nSP,timeLimit);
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

%% MultiStartHC_Invest - Multi Start Hill Climbing with Greedy Randomized initial solutions (minimizes the investment cost)
function [bestSol,bestObj,noCycles,bestTime] = MultiStartHC_Invest(nNodes,Links,lenLinks,T,sP,nSP,timeLimit)
% Multi Start Hill Climbing with initial Greedy Randomized solutions
% Objective: minimize the investment cost (upgrades to 200 Gbps)
% INPUT:
%   nNodes    - number of nodes of the network
%   Links     - matrix with the links of the network
%   lenLinks  - length (Km) of each link
%   T         - flows of both services together ([T1; T2])
%   sP        - candidate paths (sP{1,f} service, sP{2,f} backup)
%   nSP       - number of candidates of each flow
%   timeLimit - runtime limit (seconds)
% OUTPUT:
%   bestSol  - index of the selected candidate of each flow
%   bestObj  - investment cost of the best solution
%   noCycles - number of Hill Climbing runs
%   bestTime - runtime at which the best solution was found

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

%% GreedyRandomized - Builds an initial solution: random order of the flows, best candidate (investment cost) for each flow
function [sol,obj]= GreedyRandomized(nNodes,Links,lenLinks,T,sP,nSP)
% 1st alternative: random order of the flows and, for each flow, the candidate
% with the lowest investment cost together with the flows already routed
    nFlows= size(T,1);
    sol= zeros(1,nFlows);
    for f= randperm(nFlows)
        bestP= randi(nSP(f));     % if no candidate is feasible, a random one is kept
        bestF= inf;
        for p= 1:nSP(f)
            sol(f)= p;
            v= Objective(nNodes,Links,lenLinks,T,sP,sol);
            if v < bestF
                bestF= v;
                bestP= p;
            end
        end
        sol(f)= bestP;
    end
    obj= Objective(nNodes,Links,lenLinks,T,sP,sol);
end

%% HillClimbing - Improves a solution by changing the candidate of one flow at a time (best neighbour)
function [sol,obj]= HillClimbing(nNodes,Links,lenLinks,T,sP,nSP,sol,obj,t,timeLimit)
% best neighbour variant: neighbours = solutions that change the candidate of a single flow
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
                    v= Objective(nNodes,Links,lenLinks,T,sP,neigh);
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

%% Objective - Investment cost of a solution (infinite if any link needs more than 200 Gbps)
function v= Objective(nNodes,Links,lenLinks,T,sP,sol)
% investment cost of the solution; infinite if any link needs more than 200 Gbps
    [~,invest,feasible]= evalNetwork(nNodes,Links,lenLinks,T,sP,sol);
    if feasible
        v= invest;
    else
        v= inf;
    end
end

%% EvalNetwork - Calculates upgrades, investment, loads, and energy, using the professor's functions
function [energy,invest,feasible,Cap,Loads] = evalNetwork(nNodes,Links,lenLinks,T,sP,sol)
% Evaluates the energy and the investment cost of a solution
% INPUT:
%   nNodes   - number of nodes of the network
%   Links    - matrix with the links of the network
%   lenLinks - length (Km) of each link (column vector)
%   T        - flows of both services together ([T1; T2])
%   sP       - candidate paths: sP{1,f} paths (or service paths) of flow f,
%              sP{2,f} backup paths (empty for Service 1 flows)
%   sol      - index of the selected path (or pair of paths) of each flow (0 = no path)
% OUTPUT:
%   energy   - energy consumption of all links
%   invest   - investment cost (upgrade from 100 to 200 Gbps)
%   feasible - false if any link needs more than 200 Gbps
%   Cap      - required capacity in each direction of each link (calcLinkBand1to1)
%   Loads    - load of each link without failures (service paths only)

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
function R = calcSolution(nNodes,Links,L,A,T,sP,sol,nT1)
% Computes all the requested results of a solution
% INPUT:
%   nNodes, Links, L - network (number of nodes, links and lengths)
%   A                - availability of each link (square matrix)
%   T, sP, sol       - flows, candidate paths and solution (see evalNetwork)
%   nT1              - number of Service 1 flows (the first ones in T)
% OUTPUT:
%   R - structure with availabilities, capacities, investment, loads and energy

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

%% calcLinkBand1to1 (MATLABcodes) - Required capacity on each link with 1:1 protection (worst single link failure); used to find the upgraded links of each solution
function Loads= calcLinkBand1to1(nNodes,Links,T,sP,Solution)
    nFlows= size(T,1);
    nLinks= size(Links,1);
    aux= zeros(nNodes);
    for i= 1:nFlows
        if Solution(i)>0
            path= sP{1,i}{Solution(i)};
            for j=2:length(path)
                aux(path(j-1),path(j))= aux(path(j-1),path(j)) + T(i,3);
                aux(path(j),path(j-1))= aux(path(j),path(j-1)) + T(i,4);
            end
        end
    end
    for link= 1:nLinks
        aux2= zeros(nNodes);
        t1= Links(link,1);
        t2= Links(link,2);
        for i= 1:nFlows
            if Solution(i)>0
                path= sP{1,i}{Solution(i)};
                pathdif= find(path==t1 | path==t2);
                if length(pathdif)<2 || pathdif(2)-pathdif(1)>1
                    for j=2:length(path)
                        aux2(path(j-1),path(j))= aux2(path(j-1),path(j)) + T(i,3);
                        aux2(path(j),path(j-1))= aux2(path(j),path(j-1)) + T(i,4);
                    end
                elseif ~isempty(sP{2,i})
                    path= sP{2,i}{Solution(i)};
                    for j=2:length(path)
                        aux2(path(j-1),path(j))= aux2(path(j-1),path(j)) + T(i,3);
                        aux2(path(j),path(j-1))= aux2(path(j),path(j-1)) + T(i,4);
                    end
                end
            end
        end
        aux=max(aux,aux2);
    end
    Loads= [Links zeros(nLinks,2)];
    for i= 1:nLinks
        Loads(i,3)= aux(Loads(i,1),Loads(i,2));
        Loads(i,4)= aux(Loads(i,2),Loads(i,1));
    end
end

%% calcLinkLoads (MATLABcodes) - Load of each link for the selected paths; used for the link loads and the links in sleeping mode of each solution
function Loads= calcLinkLoads(nNodes,Links,T,sP,Solution)

    nFlows= size(T,1);
    nLinks= size(Links,1);
    aux= zeros(nNodes);
    for i= 1:nFlows
        if Solution(i)>0
            path= sP{i}{Solution(i)};
            for j=2:length(path)
                aux(path(j-1),path(j))= aux(path(j-1),path(j)) + T(i,3);
                aux(path(j),path(j-1))= aux(path(j),path(j-1)) + T(i,4);
            end
        end
    end
    Loads= [Links zeros(nLinks,2)];
    for i= 1:nLinks
        Loads(i,3)= aux(Loads(i,1),Loads(i,2));
        Loads(i,4)= aux(Loads(i,2),Loads(i,1));
    end
end

%% kShortestPath (MATLABcodes) - k shortest paths between two nodes; used with the link lengths to get the k candidate paths of each Service 1 flow
function [shortestPaths, totalCosts] = kShortestPath(netCostMatrix, source, destination, k_paths)
if source > size(netCostMatrix,1) || destination > size(netCostMatrix,1)
    warning('The source or destination node are not part of netCostMatrix');
    shortestPaths=[];
    totalCosts=[];
else
    k=1;
    [path cost] = dijkstra(netCostMatrix, source, destination);
    if isempty(path)
        shortestPaths=[];
        totalCosts=[];
    else
        path_number = 1;
        P{path_number,1} = path; P{path_number,2} = cost;
        current_P = path_number;
        size_X=1;
        X{size_X} = {path_number; path; cost};
        S(path_number) = path(1);
        shortestPaths{k} = path ;
        totalCosts(k) = cost;
        while (k < k_paths   &&   size_X ~= 0 )
            for i=1:length(X)
                if  X{i}{1} == current_P
                    size_X = size_X - 1;
                    X(i) = [];
                    break;
                end
            end
            P_ = P{current_P,1};
            w = S(current_P);
            for i = 1: length(P_)
                if w == P_(i)
                    w_index_in_path = i;
                end
            end
            for index_dev_vertex= w_index_in_path: length(P_) - 1
                temp_netCostMatrix = netCostMatrix;
                for i = 1: index_dev_vertex-1
                    v = P_(i);
                    temp_netCostMatrix(v,:)=inf;
                    temp_netCostMatrix(:,v)=inf;
                end
                SP_sameSubPath=[];
                index =1;
                SP_sameSubPath{index}=P_;
                for i = 1: length(shortestPaths)
                    if length(shortestPaths{i}) >= index_dev_vertex
                        if P_(1:index_dev_vertex) == shortestPaths{i}(1:index_dev_vertex)
                            index = index+1;
                            SP_sameSubPath{index}=shortestPaths{i};
                        end
                    end
                end
                v_ = P_(index_dev_vertex);
                for j = 1: length(SP_sameSubPath)
                    next = SP_sameSubPath{j}(index_dev_vertex+1);
                    temp_netCostMatrix(v_,next)=inf;
                end
                sub_P = P_(1:index_dev_vertex);
                cost_sub_P=0;
                for i = 1: length(sub_P)-1
                    cost_sub_P = cost_sub_P + netCostMatrix(sub_P(i),sub_P(i+1));
                end
                [dev_p c] = dijkstra(temp_netCostMatrix, P_(index_dev_vertex), destination);
                if ~isempty(dev_p)
                    path_number = path_number + 1;
                    P{path_number,1} = [sub_P(1:end-1) dev_p] ;
                    P{path_number,2} =  cost_sub_P + c ;
                    S(path_number) = P_(index_dev_vertex);
                    size_X = size_X + 1;
                    X{size_X} = {path_number;  P{path_number,1} ;P{path_number,2} };
                else
                end
            end
            if size_X > 0
                shortestXCost= X{1}{3};
                shortestX= X{1}{1};
                for i = 2 : size_X
                    if  X{i}{3} < shortestXCost
                        shortestX= X{i}{1};
                        shortestXCost= X{i}{3};
                    end
                end
                current_P = shortestX;
                k = k+1;
                shortestPaths{k} = P{current_P,1};
                totalCosts(k) = P{current_P,2};
            else
            end
        end
    end
end
end

%% kShortestPathPairs (MATLABcodes) - k shortest pairs of link disjoint paths; used with the link lengths to get the k candidate pairs of each Service 2 flow
function [firstPaths,secondPaths,totalPairCosts] = kShortestPathPairs(costMatrix,source,destination,k_pairs)
    firstPaths= {};
    secondPaths= {};
    totalPairCosts= 0;
    sP1aux= {};
    sP2aux= {};
    ponteiro= 0;
    tCost= 0;
    [shortestPath,totalCost] = kShortestPath(costMatrix,source,destination,inf);
    auxP= shortestPath;
    costP= totalCost;
    for i= 1:length(costP)
        costMatrixAux= costMatrix;
        path1= auxP{i};
        for j=2:length(path1)
            costMatrixAux(path1(j),path1(j-1))= inf;
            costMatrixAux(path1(j-1),path1(j))= inf;
        end
        [shortestPath,totalCost] = kShortestPath(costMatrixAux,source,destination,k_pairs);
        for j= 1:length(totalCost)
            ponteiro= ponteiro+1;
            path2= shortestPath{j};
            sP1aux{ponteiro}= path1;
            sP2aux{ponteiro}= path2;
            tCost(ponteiro)= costP(i) + totalCost(j);
        end
    end
    [tCost,ordem]= sort(tCost);
    sP1aux= sP1aux(ordem);
    sP2aux= sP2aux(ordem);
    limite= length(sP1aux);
    pos= 1;
    ponteiro= 2;
    firstPaths{pos}= sP1aux{pos};
    secondPaths{pos}= sP2aux{pos};
    totalPairCosts(pos)= tCost(pos);
    while ponteiro<limite && pos < k_pairs
        copiar= true;
        for i= 1:pos
            if isequal(sP1aux{ponteiro},secondPaths{i}) && isequal(sP2aux{ponteiro},firstPaths{i})
                copiar= false;
                break;
            end
        end
        if copiar
            pos= pos+1;
            firstPaths{pos}= sP1aux{ponteiro};
            secondPaths{pos}= sP2aux{ponteiro};
            totalPairCosts(pos)= tCost(ponteiro);
        end
        ponteiro= ponteiro+1;
    end
end

%% dijkstra (MATLABcodes) - Shortest path between two nodes; used inside kShortestPath and kShortestPathPairs
function [shortestPath, totalCost] = dijkstra(netCostMatrix, s, d)
n = size(netCostMatrix,1);
for i = 1:n
    farthestPrevHop(i) = i;
    farthestNextHop(i) = i;
end
visited(1:n) = false;
distance(1:n) = inf;
parent(1:n) = 0;
distance(s) = 0;
for i = 1:(n-1),
    temp = [];
    for h = 1:n,
         if ~visited(h)
             temp=[temp distance(h)];
         else
             temp=[temp inf];
         end
     end;
     [t, u] = min(temp);
     visited(u) = true;
     for v = 1:n,
         if ( ( netCostMatrix(u, v) + distance(u)) < distance(v) )
             distance(v) = distance(u) + netCostMatrix(u, v);
             parent(v) = u;
         end;
     end;
end;
shortestPath = [];
if parent(d) ~= 0
    t = d;
    shortestPath = [d];
    while t ~= s
        p = parent(t);
        shortestPath = [p shortestPath];

        if netCostMatrix(t, farthestPrevHop(t)) < netCostMatrix(t, p)
            farthestPrevHop(t) = p;
        end;
        if netCostMatrix(p, farthestNextHop(p)) < netCostMatrix(p, t)
            farthestNextHop(p) = t;
        end;
        t = p;
    end;
end;
totalCost = distance(d);
end
