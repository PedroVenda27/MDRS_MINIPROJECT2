%% Task 1 - Solution with the most available path (and pair of paths)
clear; clc;

load('../InputDataProject2.mat')        % Nodes, Links, L, T1, T2
nNodes= size(Nodes,1);
nLinks= size(Links,1);
nT1= size(T1,1);                     % Flows Service 1
nT2= size(T2,1);                     % Flows Service 2
T= [T1; T2];                         
nFlows= nT1 + nT2;
lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));   % Length of each link (Km)

% Availability of each link. Using Vasseur Model
MTTR= 12;
CC= 220;
MTBF= (CC*365*24)./L;
A= MTBF./(MTBF + MTTR);
A(isnan(A))= 1;
costA= -log(A);                       

%% Paths of the solution
% sP{1,f}{1} - Normal Path (Service 1); Service Path (Service 2) 
% sP{2,f}{1} - Backup Path (Service 2) 
sP= cell(2,nFlows);

% Service 1 - Most available path / Shortest path
for f= 1:nT1
    [path,~]= kShortestPath(costA,T(f,1),T(f,2),1);
    sP{1,f}= path;
    sP{2,f}= [];
end

% Service 2: pair of disjoint / Highest availability 
% (all pairs are computed and the best one is selected)
for f= nT1+1:nFlows
    [firstPaths,secondPaths,~]= kShortestPathPairs(costA,T(f,1),T(f,2),inf);
    bestAv= -1;
    for i= 1:length(firstPaths)
        a1= prod(A(sub2ind(size(A),firstPaths{i}(1:end-1),firstPaths{i}(2:end))));
        a2= prod(A(sub2ind(size(A),secondPaths{i}(1:end-1),secondPaths{i}(2:end))));
        av= 1 - (1-a1)*(1-a2);
        if av > bestAv
            bestAv= av;
            best= i;
        end
    end
    sP{1,f}= firstPaths(best);       
    sP{2,f}= secondPaths(best);
    fprintf("Path pair of flow %d computed\n", f-nT1);
end

sol= ones(1,nFlows);                
R= calcSolution(nNodes,Links,L,A,T,sP,sol,nT1);

%% 1.a
% Average availability of each service
fprintf("\n1.a\n");
for f= 1:nFlows
    if f <= nT1
        fprintf("S1 flow %2d (%2d->%2d): avail. = %.7f  Path: %s\n", f, T(f,1), T(f,2), R.avail(f), num2str(sP{1,f}{1}));
    else
        fprintf("S2 flow %2d (%2d->%2d): avail. = %.7f  Service: %s | Backup: %s\n", f-nT1, T(f,1), T(f,2), ...
            R.avail(f), num2str(sP{1,f}{1}), num2str(sP{2,f}{1}));
    end
end
fprintf("Avg. availability Service 1 = %.7f\n", R.availS1);
fprintf("Avg. availability Service 2 = %.7f\n", R.availS2);

%% 1.b
% Required capacity in each direction of each link (calcLinkBand1to1)
fprintf("\n1.b\n");
for i= 1:nLinks
    fprintf("{%2d-%2d}: %6.1f %6.1f Gbps", Links(i,1), Links(i,2), R.Cap(i,3), R.Cap(i,4));
    if R.reqCap(i) > 200
        fprintf("  -> more than 200 Gbps!");
    elseif R.reqCap(i) > 100
        fprintf("  -> upgrade to 200 Gbps (cost %.1f)", 500 + 0.5*lenLinks(i));
    end
    fprintf("\n");
end
fprintf("Upgraded links (%d):", numel(R.upgraded));
fprintf(" {%d-%d}", Links(R.upgraded,:)');
fprintf("\nInvestment cost = %.1f\n", R.invest);

%% 1.c
% Link loads without failures
fprintf("\n1.c\n");
for i= 1:nLinks
    fprintf("{%2d-%2d}: %6.1f %6.1f Gbps\n", Links(i,1), Links(i,2), R.Loads(i,3), R.Loads(i,4));
end
fprintf("Worst link load = %.2f Gbps\n", R.worstLoad);
fprintf("Avg. link load  = %.2f Gbps\n", R.avgLoad);

%% 1.d
% Calculate Energy Consumption and identify Sleeping Mode Links 
fprintf("\n1.d\n");
fprintf("Energy consumption = %.1f\n", R.energy);
fprintf("Links in sleeping mode (%d):", numel(R.sleeping));
fprintf(" {%d-%d}", Links(R.sleeping,:)');
fprintf("\n");

% save for Task 4
save('Task1_resultados.mat','R','sP','sol');

%% plots
figure;
bar(1:nLinks, R.Cap(:,3:4));
hold on
plot([0 nLinks+1], [100 100], 'r--', 'LineWidth', 1.2);
plot([0 nLinks+1], [200 200], 'k--', 'LineWidth', 1.2);
hold off
grid on
xticks(1:nLinks)
xticklabels(compose('%d-%d', Links(:,1), Links(:,2)))
xtickangle(90)
ylabel('Required capacity (Gbps)')
legend('Direction 1', 'Direction 2', '100 Gbps', '200 Gbps', 'Location', 'northwest');
title('1.b - Required capacity per link');

figure;
bar(1:nLinks, R.Loads(:,3:4));
grid on
xticks(1:nLinks)
xticklabels(compose('%d-%d', Links(:,1), Links(:,2)))
xtickangle(90)
ylabel('Link load (Gbps)')
legend('Direction 1', 'Direction 2', 'Location', 'northwest');
title('1.c - Link loads without failures');

%%  ----------  FUNCTIONS  ------------

% Created Functions by Ourselfs: evalNetwork, calcSolution, pathAvail
% Some Functions used are based or copied by MATLABcodes:  calcLinkBand1to1, calcLinkLoads, kShortestPath, kShortestPathPairs, dijkstra

%% EvalNetwork - Calculates upgrades, investment, loads, and energy, using the professor's values
% Evaluates the energy and the investment cost of a solution

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; sol )      
% OUTPUT:  energy ; invest ; feasible ; Cap ; Loads )   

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

%% CalcSolution - Combines everything and calculates the availability of each service.
% Computes all the requested results of a solution
function R = calcSolution(nNodes,Links,L,A,T,sP,sol,nT1)
% INPUT: nNodes; Links; L ; A ; T ; sP ; sol ; nT1              
% OUTPUT: R - structure with availabilities, capacities, investment, loads and energy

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

%% - pathAvail	Availability of a path (product of the links)
function a= pathAvail(A,path)
    a= prod(A(sub2ind(size(A),path(1:end-1),path(2:end))));
end

%% calcLinkBand1to1 (MATLABcodes) - Required capacity on each link with 1:1 protection (worst single link failure); used in 1.b to find the upgraded links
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

%% calcLinkLoads (MATLABcodes) - Load of each link for the selected paths; used in 1.c (link loads) and 1.d (links in sleeping mode)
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

%% kShortestPath (MATLABcodes) - k shortest paths between two nodes; used with cost -log(A) to get the most available path of each Service 1 flow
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

%% kShortestPathPairs (MATLABcodes) - k shortest pairs of link disjoint paths; used to get all pairs of each Service 2 flow and choose the most available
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
